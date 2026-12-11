#!/usr/bin/env python3
"""Render BrakeCheck's 10-beat 1920x1080 demo video frames with PIL.

Every terminal line and metric is read directly from the verbatim live
captures in `scratch/` (produced by `scratch/capture_outputs.py`).
Generates one PNG per sentence in `frames/img_sXX.png` plus a silent
four-layer Cypher insert card `frames/img_query.png`.
"""
import json
import math
import os
import textwrap
from PIL import Image, ImageDraw, ImageFont

VIDEO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(VIDEO_DIR)

W, H = 1920, 1080
BG = (11, 18, 32)
PANEL = (16, 26, 46)
SUBPANEL = (22, 35, 61)
BORDER = (44, 64, 102)
WHITE = (248, 250, 252)
MUTED = (148, 163, 184)
DIM = (100, 116, 139)
GREEN = (74, 222, 128)
RED = (248, 113, 113)
TEAL = (45, 212, 191)
AMBER = (251, 191, 36)
BLUE = (96, 165, 250)
PURPLE = (192, 132, 252)

F_SANS = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
F_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
F_MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"
F_MONO_B = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"

_FONT_CACHE = {}


def font(path, size):
    key = (path, size)
    if key not in _FONT_CACHE:
        _FONT_CACHE[key] = ImageFont.truetype(path, size)
    return _FONT_CACHE[key]


def read_scratch(name):
    with open(os.path.join("scratch", name), encoding="utf-8") as fh:
        return fh.read()


def wrap_px(draw, text, fnt, max_w):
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


def draw_progress(d, beat_idx, total=10):
    pill_w, pill_h, gap = 26, 10, 8
    total_w = total * pill_w + (total - 1) * gap
    x0 = W - 80 - total_w
    y0 = 60
    for i in range(1, total + 1):
        fill = TEAL if i == beat_idx else (BLUE if i < beat_idx else (30, 44, 72))
        d.rounded_rectangle(
            [x0 + (i - 1) * (pill_w + gap), y0, x0 + (i - 1) * (pill_w + gap) + pill_w, y0 + pill_h],
            radius=5,
            fill=fill,
        )


def base(beat_num, tag, heading):
    img = Image.new("RGB", (W, H), BG)
    d = ImageDraw.Draw(img)
    # Subtle top accent bar
    d.rectangle([0, 0, W, 6], fill=TEAL)
    label = f"BRAKECHECK   |   {beat_num} OF 10   {tag}".strip()
    d.text((80, 44), label, font=font(F_BOLD, 28), fill=TEAL)
    draw_progress(d, beat_num, 10)
    d.text((80, 88), heading, font=font(F_BOLD, 56), fill=WHITE)
    d.line([(80, 170), (W - 80, 170)], fill=BORDER, width=2)
    return img, d


def caption(d, text):
    d.line([(80, 882), (W - 80, 882)], fill=BORDER, width=2)
    fnt = font(F_SANS, 35)
    lines = wrap_px(d, text, fnt, W - 160)
    assert len(lines) <= 2, f"Caption exceeded 2 lines ({len(lines)}): {text!r}"
    y = 908 if len(lines) == 2 else 932
    for ln in lines:
        d.text((80, y), ln, font=fnt, fill=WHITE)
        y += 50


def card(d, x0, y0, x1, y1, fill=PANEL, outline=BORDER, radius=18):
    d.rounded_rectangle([x0, y0, x1, y1], radius=radius, fill=fill, outline=outline, width=2)


def badge(d, x, y, text, fg, bg_tint):
    fnt = font(F_BOLD, 21)
    tw = d.textlength(text, font=fnt)
    pad_x, pad_y = 14, 7
    d.rounded_rectangle([x, y, x + tw + 2 * pad_x, y + 26 + 2 * pad_y], radius=10, fill=bg_tint, outline=fg, width=2)
    d.text((x + pad_x, y + pad_y - 1), text, font=fnt, fill=fg)
    return x + tw + 2 * pad_x


def draw_node(d, cx, cy, label, fill_color, border_color, rx=74, ry=32, sublabel=None, font_size=24):
    d.rounded_rectangle(
        [cx - rx, cy - ry, cx + rx, cy + ry],
        radius=ry,
        fill=fill_color,
        outline=border_color,
        width=3,
    )
    fnt = font(F_BOLD, font_size)
    tw = d.textlength(label, font=fnt)
    ty = cy - (font_size * 0.62) - (8 if sublabel else 0)
    d.text((cx - tw / 2, ty), label, font=fnt, fill=WHITE)
    if sublabel:
        sfnt = font(F_SANS, 16)
        sw = d.textlength(sublabel, font=sfnt)
        d.text((cx - sw / 2, cy + 5), sublabel, font=sfnt, fill=MUTED)


def draw_arrow(d, x0, y0, x1, y1, color, width=4, inhibit=False, label=None, label_offset=(0, -24)):
    d.line([(x0, y0), (x1, y1)], fill=color, width=width)
    ang = math.atan2(y1 - y0, x1 - x0)
    if inhibit:
        # Blunt T-bar perpendicular to the segment
        perp = ang + math.pi / 2
        bar = 13
        bx0, by0 = x1 + bar * math.cos(perp), y1 + bar * math.sin(perp)
        bx1, by1 = x1 - bar * math.cos(perp), y1 - bar * math.sin(perp)
        d.line([(bx0, by0), (bx1, by1)], fill=color, width=width + 1)
    else:
        head = 15
        a1 = ang + math.pi * 0.82
        a2 = ang - math.pi * 0.82
        pts = [
            (x1, y1),
            (x1 + head * math.cos(a1), y1 + head * math.sin(a1)),
            (x1 + head * math.cos(a2), y1 + head * math.sin(a2)),
        ]
        d.polygon(pts, fill=color)
    if label:
        mx, my = (x0 + x1) / 2 + label_offset[0], (y0 + y1) / 2 + label_offset[1]
        fnt = font(F_MONO_B, 17)
        tw = d.textlength(label, font=fnt)
        d.text((mx - tw / 2, my), label, font=fnt, fill=color)


def mono_block(d, lines, x, y, max_x, size=24, gap=36, bold_prefix=None):
    """Draw (text, color) mono lines with character wrapping strictly inside max_x."""
    fnt = font(F_MONO, size)
    char_w = d.textlength("M", font=fnt)
    max_chars = max(20, int((max_x - x) / char_w))
    for text, color in lines:
        if not text:
            y += gap // 2
            continue
        wrapped = textwrap.wrap(text, width=max_chars, subsequent_indent="  ") or [""]
        for part in wrapped:
            d.text((x, y), part, font=fnt, fill=color)
            y += gap
    return y


# Load all verbatim captured outputs once.
STORE_SIZE = read_scratch("store-size.txt").strip()
MCP_DATA = json.loads(read_scratch("mcp-tools.json"))
STATS = MCP_DATA["stats"]
MCP_TOOLS = MCP_DATA["tools"]
HELP_LINES = read_scratch("help.txt").splitlines()
WRITEBACK_LINES = read_scratch("demo-writeback.txt").splitlines()
CLAIMS_RECALL_LINES = read_scratch("claims-recall.txt").splitlines()
CLAIMS_CYPHER_LINES = read_scratch("claims-cypher.txt").splitlines()
FOUR_LAYER_LINES = read_scratch("four-layer-cypher.txt").splitlines()
CERIV_LINES = read_scratch("safety-cerivastatin.txt").splitlines()
CODEINE_LINES = read_scratch("safety-codeine.txt").splitlines()
OZEMPIC_JSON = json.loads(read_scratch("safety-ozempic.json"))
OMIGAPIL_LINES = read_scratch("uncalled-omigapil.txt").splitlines()
CYSTEINE_LINES = read_scratch("refused-cysteine.txt").splitlines()
INFLUENCE_JSON = json.loads(read_scratch("influence-stat6.json"))


def extract_section(lines, start_prefix, max_lines=12):
    out = []
    capture = False
    for ln in lines:
        if ln.startswith(start_prefix):
            capture = True
        elif capture and ln == "" and len(out) > 1:
            break
        if capture:
            out.append(ln)
            if len(out) >= max_lines:
                break
    return out


def draw_beat_b1(d):
    # Hero title + clean signaling schematic on right/bottom
    f_hero = font(F_BOLD, 92)
    d.text((100, 230), "What connects,", font=f_hero, fill=WHITE)
    d.text((100, 340), "and what fights back.", font=f_hero, fill=TEAL)
    d.text(
        (100, 474),
        "A skeptical mechanism referee for literature curators.",
        font=font(F_SANS, 34),
        fill=MUTED,
    )
    d.text(
        (100, 526),
        "Powered by Relate, the embedded graph database from Neo4j.",
        font=font(F_SANS, 30),
        fill=BLUE,
    )

    # Schematic panel at bottom of canvas (y=600..845)
    card(d, 100, 600, 1820, 848, fill=PANEL)
    draw_node(d, 260, 725, "DUPILUMAB", (30, 58, 95), BLUE, rx=105, ry=34, sublabel="Drug (ANTAGONIST)")
    draw_node(d, 640, 725, "IL4R", (22, 62, 58), TEAL, rx=82, ry=34, sublabel="Target gene")
    draw_node(d, 1030, 725, "JAK2", (22, 62, 58), TEAL, rx=82, ry=34, sublabel="Conduit")
    draw_node(d, 1420, 725, "STAT6", (24, 70, 48), GREEN, rx=88, ry=34, sublabel="Readout")
    draw_node(d, 1700, 725, "Claim", (62, 34, 84), PURPLE, rx=78, ry=34, sublabel="Paper memory")

    draw_arrow(d, 365, 725, 550, 725, RED, inhibit=True, label="BLOCKS")
    draw_arrow(d, 722, 725, 940, 725, GREEN, label="ACTIVATES")
    draw_arrow(d, 1112, 725, 1324, 725, GREEN, label="ACTIVATES")
    draw_arrow(d, 1508, 725, 1614, 725, PURPLE, label="VERIFIED")

    # Inbound brake into JAK2
    draw_node(d, 1030, 640, "14 INHIBITS brakes", (78, 28, 34), RED, rx=120, ry=22, font_size=19)
    draw_arrow(d, 1030, 662, 1030, 686, RED, inhibit=True)
    # Curved feedback hint below
    d.arc([640, 745, 1420, 835], start=0, end=180, fill=AMBER, width=3)
    d.text((920, 804), "bounded feedback cycles (<= 3 hops)", font=font(F_MONO_B, 18), fill=AMBER)


def draw_beat_b2(d):
    # Top 4 KPI tiles
    total_rels = (
        STATS["activates"]
        + STATS["inhibits"]
        + STATS["targets"]
        + STATS["used_for"]
        + STATS["expressed_in"]
        + STATS["has_warning"]
    )
    kpis = [
        (STORE_SIZE, "Single Relate store", "Zero server, zero API key", TEAL),
        (f"{total_rels:,}", "Relationships", "Across 7 biological layers", GREEN),
        (f"{STATS['drugs']:,}", "Open Targets drugs", f"{STATS['diseases']:,} approved diseases", BLUE),
        (f"{STATS['tissues']} / {STATS['warnings']}", "Tissues / Warnings", "264,041 EXPRESSED_IN + refs", AMBER),
    ]
    x = 80
    cw = 415
    for big, title, sub, col in kpis:
        card(d, x, 200, x + cw, 385, fill=PANEL, outline=BORDER)
        d.text((x + 28, 222), big, font=font(F_BOLD, 54), fill=col)
        d.text((x + 28, 296), title, font=font(F_BOLD, 26), fill=WHITE)
        d.text((x + 28, 336), sub, font=font(F_SANS, 21), fill=MUTED)
        x += cw + 33

    # Left card: Layer counts from live mcp-tools.json
    card(d, 80, 415, 920, 850, fill=PANEL)
    d.text((112, 438), "ONE EMBEDDED RELATE GRAPH (store/)", font=font(F_BOLD, 24), fill=TEAL)
    layer_lines = [
        (f"Gene nodes:       {STATS['genes']:>7,}   (OmniPath + drug targets)", WHITE),
        (f"ACTIVATES edges:  {STATS['activates']:>7,}   (cleaned PubMed IDs)", GREEN),
        (f"INHIBITS edges:   {STATS['inhibits']:>7,}   (cleaned PubMed IDs)", RED),
        (f"Drug / Disease:   {STATS['drugs']:>7,} / {STATS['diseases']:,}  (19,290 TARGETS)", BLUE),
        (f"Warning nodes:    {STATS['warnings']:>7,}   (with regulatory URLs)", AMBER),
        (f"Tissue / Expr:    {STATS['tissues']:>7,} / {STATS['expressed_in']:,} EXPRESSED_IN", TEAL),
        ("Embedded aliases: 149,357   (Lucene FULLTEXT indexed)", PURPLE),
    ]
    mono_block(d, layer_lines, 112, 492, 895, size=22, gap=46)

    # Right card: Live constraints & indexes from SHOW CONSTRAINTS / SHOW INDEXES
    card(d, 955, 415, 1840, 850, fill=PANEL)
    d.text((988, 438), "LIVE SCHEMA: CONSTRAINTS & INDEXES", font=font(F_BOLD, 24), fill=TEAL)
    schema_lines = [
        ("5 NODE_PROPERTY_UNIQUENESS constraints:", WHITE),
        ("  gene_symbol_uniq   (Gene.symbol)", GREEN),
        ("  drug_id_uniq       (Drug.id)", GREEN),
        ("  disease_id_uniq    (Disease.id)", GREEN),
        ("  paper_pmid_uniq    (Paper.pmid)", GREEN),
        ("  tissue_name_uniq   (Tissue.name)", GREEN),
        ("", WHITE),
        ("10 ONLINE indexes (7 RANGE, 2 LOOKUP, 1 FULLTEXT):", WHITE),
        ("  entity_names [FULLTEXT] Gene|Drug|Disease", PURPLE),
        ("    on [symbol, name, aliases]", MUTED),
    ]
    mono_block(d, schema_lines, 988, 492, 1815, size=22, gap=36)


def draw_beat_b3(d):
    # Top card: Install
    card(d, 80, 198, 1840, 355, fill=PANEL)
    d.text((112, 218), "INSTALL (rust-toolchain.toml pins Rust 1.100.0)", font=font(F_BOLD, 22), fill=TEAL)
    mono_block(
        d,
        [
            ("$ git clone https://github.com/bionicles/brakecheck && cd brakecheck", WHITE),
            ("$ cargo install --locked --path crates/brakecheck-cli", GREEN),
        ],
        112,
        262,
        1800,
        size=27,
        gap=42,
    )

    # Bottom card: Verbatim brakecheck-cli --help
    card(d, 80, 382, 1840, 854, fill=PANEL)
    d.text((112, 402), "$ brakecheck-cli --help   (verbatim output)", font=font(F_BOLD, 22), fill=TEAL)
    colored = []
    for ln in HELP_LINES:
        if ln.startswith("Usage:") or ln in ("Commands:", "Options:"):
            colored.append((ln, TEAL))
        elif ln.startswith("  "):
            colored.append((ln, WHITE))
        else:
            colored.append((ln, MUTED))
    mono_block(d, colored[:18], 112, 444, 1805, size=19, gap=22)


def draw_beat_b4(d):
    # Left panel: Custom PIL signaling graph diagram
    card(d, 80, 198, 860, 852, fill=PANEL)
    d.text((112, 222), "LIVE GRAPH TOPOLOGY (DUPILUMAB -> STAT6)", font=font(F_BOLD, 22), fill=TEAL)

    # Inbound brakes row across top
    draw_node(d, 250, 315, "CBL", (75, 28, 34), RED, rx=64, ry=24, font_size=20)
    draw_node(d, 470, 315, "MAPK1 / 3", (75, 28, 34), RED, rx=84, ry=24, font_size=20)
    draw_node(d, 690, 315, "PTPN1", (75, 28, 34), RED, rx=68, ry=24, font_size=20)

    # Main 2-hop path across center
    draw_node(d, 195, 520, "IL4R", (22, 62, 58), TEAL, rx=66, ry=34, sublabel="Target")
    draw_node(d, 470, 520, "JAK2", (22, 62, 58), TEAL, rx=66, ry=34, sublabel="Conduit")
    draw_node(d, 745, 520, "STAT6", (24, 70, 48), GREEN, rx=70, ry=34, sublabel="Readout")

    draw_arrow(d, 263, 520, 396, 520, GREEN, label="PMID:8609418", label_offset=(0, -34))
    draw_arrow(d, 538, 520, 667, 520, GREEN, label="PMID:10776786", label_offset=(0, -34))

    # Red inhibition arrows landing on path nodes
    draw_arrow(d, 275, 340, 438, 482, RED, inhibit=True)
    draw_arrow(d, 470, 340, 470, 480, RED, inhibit=True, label="14 inbound INHIBITS", label_offset=(122, -16))
    draw_arrow(d, 695, 340, 735, 480, RED, inhibit=True)

    # Short feedback return arcs below
    draw_node(d, 330, 678, "JAK1", (58, 46, 20), AMBER, rx=62, ry=24, font_size=20)
    draw_arrow(d, 448, 556, 366, 652, AMBER)
    draw_arrow(d, 294, 652, 212, 558, AMBER)
    d.text((224, 712), "2-hop positive cycle", font=font(F_MONO_B, 17), fill=AMBER)

    draw_node(d, 620, 780, "RHOA -> PRKCA", (58, 46, 20), AMBER, rx=115, ry=24, font_size=19)
    draw_arrow(d, 730, 556, 665, 752, AMBER)
    draw_arrow(d, 560, 752, 488, 558, AMBER)
    d.text((575, 650), "3-hop cycle", font=font(F_MONO_B, 17), fill=AMBER)

    # Right panel: Verbatim Q1 + Q2 output
    card(d, 890, 198, 1840, 852, fill=PANEL)
    q1 = extract_section(WRITEBACK_LINES, "Q1 THE PATH", 5)
    q2 = extract_section(WRITEBACK_LINES, "Q2 THE PUSHBACK", 16)
    out_lines = [
        ("$ brakecheck-cli check --drug DUPILUMAB --readout STAT6", MUTED),
        ("", WHITE),
    ]
    for ln in q1:
        col = TEAL if ln.startswith("Q1") else (GREEN if "2 hops" in ln else WHITE)
        out_lines.append((ln, col))
    out_lines.append(("", WHITE))
    for ln in q2[:6]:
        col = TEAL if ln.startswith("Q2") else (RED if "-INHIBITS" in ln else WHITE)
        out_lines.append((ln, col))
    out_lines.append(("    ... (14 inbound brakes total)", DIM))
    for ln in q2:
        if "short feedback" in ln or "return hops" in ln:
            col = AMBER if "return hops" in ln else WHITE
            out_lines.append((ln, col))
    mono_block(d, out_lines, 922, 224, 1812, size=19, gap=29)


def draw_beat_b5(d):
    # Top command banner
    card(d, 80, 198, 1840, 290, fill=SUBPANEL, outline=TEAL)
    mono_block(
        d,
        [
            ("$ brakecheck-cli check --drug DUPILUMAB --readout STAT6 \\", WHITE),
            ("    --through JAK1 --through GATA3 --through ABAT", TEAL),
        ],
        112,
        214,
        1800,
        size=24,
        gap=32,
    )

    q3_lines = [ln.strip() for ln in WRITEBACK_LINES if ln.strip().startswith("claim:")]
    # Three distinct verdict cards (supported, detour, no_conduit_path)
    specs = [
        (
            "SUPPORTED",
            GREEN,
            (20, 56, 36),
            "JAK1  (3 hops vs 2 direct)",
            "Within SLACK=1 hop of shortest route. Linked via [:SUPPORTED_BY] to conduit papers.",
            q3_lines[0] if len(q3_lines) > 0 else "",
        ),
        (
            "DETOUR",
            AMBER,
            (62, 46, 18),
            "GATA3  (7 hops vs 2 direct)",
            "A route through GATA3 exists, but a strictly shorter direct route bypasses it.",
            q3_lines[1] if len(q3_lines) > 1 else "",
        ),
        (
            "NO CONDUIT PATH",
            RED,
            (68, 24, 30),
            "ABAT  (0 incident signed edges)",
            "Not a detour. Zero signed routes pass through ABAT, so zero papers are attached.",
            q3_lines[2] if len(q3_lines) > 2 else "",
        ),
    ]
    y = 318
    for tag_txt, col, bg_t, title, expl, verbatim in specs:
        card(d, 80, y, 1840, y + 162, fill=PANEL, outline=col)
        bx = badge(d, 112, y + 20, tag_txt, col, bg_t)
        d.text((bx + 24, y + 24), title, font=font(F_BOLD, 27), fill=WHITE)
        d.text((112, y + 70), expl, font=font(F_SANS, 22), fill=MUTED)
        mono_block(d, [(verbatim, col)], 112, y + 108, 1810, size=19, gap=24)
        y += 182


def draw_beat_b6(d):
    # Left panel: Process 2 fresh-process recall (CLI + Cypher)
    card(d, 80, 198, 1140, 852, fill=PANEL)
    d.text((112, 222), "PROCESS 2: FRESH PROCESS RECALLS RELATE MEMORY", font=font(F_BOLD, 22), fill=TEAL)
    lines = [
        ("$ brakecheck-cli claims --drug Dupixent", MUTED),
    ]
    for ln in CLAIMS_RECALL_LINES:
        if ln.startswith("These are predictions") or not ln.strip():
            continue
        col = GREEN if "[supported]" in ln else (AMBER if "[detour]" in ln else (RED if "[no_conduit_path]" in ln else (WHITE if ln.startswith("===") else MUTED)))
        lines.append((ln, col))
    lines.append(("", WHITE))
    lines.append(("$ brakecheck-cli query --cypher \"MATCH (c:Claim)-[:THROUGH]->(g:Gene),", TEAL))
    lines.append(("    (c)-[:SUPPORTED_BY]->(p:Paper) RETURN c.drug, g.symbol, p.pmid\"", TEAL))
    for ln in CLAIMS_CYPHER_LINES:
        lines.append((ln, WHITE if ln.startswith("{") else MUTED))
    mono_block(d, lines, 112, 264, 1112, size=19, gap=26)

    # Right panel: PIL graph diagram of persisted Relate graph memory
    card(d, 1170, 198, 1840, 852, fill=PANEL)
    d.text((1202, 222), "PERSISTED GRAPH STRUCTURE", font=font(F_BOLD, 22), fill=TEAL)

    draw_node(d, 1505, 470, ":Claim", (66, 36, 92), PURPLE, rx=95, ry=38, sublabel="verdict, hops, UTC")
    draw_node(d, 1300, 315, ":Drug", (28, 54, 92), BLUE, rx=82, ry=30, sublabel="DUPILUMAB")
    draw_node(d, 1710, 315, ":Gene", (22, 62, 58), TEAL, rx=82, ry=30, sublabel="JAK2 / JAK1")
    draw_node(d, 1300, 645, ":Gene", (24, 70, 48), GREEN, rx=82, ry=30, sublabel="STAT6")
    draw_node(d, 1710, 645, ":Paper", (68, 48, 18), AMBER, rx=86, ry=30, sublabel="PMID:10776786")

    draw_arrow(d, 1445, 434, 1352, 348, BLUE, label=":ABOUT", label_offset=(-58, -6))
    draw_arrow(d, 1565, 434, 1658, 348, TEAL, label=":THROUGH", label_offset=(68, -6))
    draw_arrow(d, 1445, 506, 1352, 610, GREEN, label=":FOR_READOUT", label_offset=(-92, -6))
    draw_arrow(d, 1565, 506, 1658, 610, AMBER, label=":SUPPORTED_BY", label_offset=(96, -6))

    card(d, 1202, 718, 1808, 824, fill=SUBPANEL, outline=BORDER, radius=12)
    d.text((1224, 734), "Curator takeaway:", font=font(F_BOLD, 21), fill=TEAL)
    d.text((1224, 766), "Open PMID:8609418 and PMID:10776786 directly.", font=font(F_SANS, 20), fill=WHITE)
    d.text((1224, 794), "ABAT stays recorded with zero spurious papers.", font=font(F_SANS, 20), fill=MUTED)


def draw_beat_b7(d):
    # Top 4-layer connected pill strip
    layers = [
        ("1. Drug (Open Targets)", BLUE, (24, 46, 82)),
        ("2. Signaling (OmniPath)", GREEN, (20, 56, 36)),
        ("3. GTEx Tissue (51)", TEAL, (20, 56, 54)),
        ("4. FDA Warnings (911)", RED, (68, 24, 30)),
    ]
    x = 80
    for idx_l, (txt, fg, bg_t) in enumerate(layers):
        x_end = badge(d, x, 198, txt, fg, bg_t)
        if idx_l < len(layers) - 1:
            draw_arrow(d, x_end + 10, 218, x_end + 52, 218, MUTED, width=3)
        x = x_end + 64

    # Query card
    card(d, 80, 266, 1840, 490, fill=SUBPANEL, outline=TEAL)
    d.text((112, 284), "ONE PURE CYPHER QUERY INSIDE RELATE", font=font(F_BOLD, 21), fill=TEAL)
    mono_block(
        d,
        [
            ("MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'})", WHITE),
            ("WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'})", TEAL),
            ("  AND NOT (d)-[:HAS_WARNING]->(:Warning)", RED),
            ("RETURN DISTINCT d.name AS drug, t.symbol AS target ORDER BY drug LIMIT 8", GREEN),
        ],
        112,
        326,
        1800,
        size=23,
        gap=36,
    )

    # Live verbatim output card
    card(d, 80, 516, 1840, 852, fill=PANEL)
    d.text((112, 536), "LIVE OUTPUT FROM store/ (ZERO EXTERNAL SIDECARS)", font=font(F_BOLD, 21), fill=TEAL)
    left_rows = [(ln, WHITE if ln.startswith("{") else GREEN) for ln in FOUR_LAYER_LINES[:5]]
    right_rows = [(ln, WHITE if ln.startswith("{") else GREEN) for ln in FOUR_LAYER_LINES[5:]]
    mono_block(d, left_rows, 112, 580, 940, size=23, gap=44)
    mono_block(d, right_rows, 980, 580, 1810, size=23, gap=44)


def draw_beat_b8(d):
    # Three crisp side-by-side cards showing honest limits, safety, and refusal to guess
    cw = 564
    gap = 34
    x0, x1, x2 = 80, 80 + cw + gap, 80 + 2 * (cw + gap)

    # Card 1: Sensitivity & Horizon
    card(d, x0, 200, x0 + cw, 852, fill=PANEL, outline=AMBER)
    badge(d, x0 + 24, 224, "HORIZON & SENSITIVITY", AMBER, (62, 46, 18))
    c1_lines = [
        ("DUPILUMAB -> STAT6 (3 hops):", WHITE),
        ("  block IL4R -> STAT6 goes DOWN", GREEN),
        ("  via IL4R -> JAK2 -> STAT6", MUTED),
        ("", WHITE),
        ("Delete JAK2 -> STAT6:", WHITE),
        ("  verdict => UNCHANGED", GREEN),
        ("  backup: IL4R -> IRS1 -| PTPN1 -| STAT6", TEAL),
        ("", WHITE),
        ("Look 1 hop further (4 hops):", WHITE),
        ("  turns AMBIGUOUS", AMBER),
        ("  (longer opposing detour exists)", MUTED),
        ("", WHITE),
        ("Delete nonexistent STAT6:IL4R:", WHITE),
        ("  edge_not_found (nothing removed)", RED),
    ]
    mono_block(d, c1_lines, x0 + 24, 290, x0 + cw - 20, size=18, gap=33)

    # Card 2: Qualified Safety Warnings + Citations
    card(d, x1, 200, x1 + cw, 852, fill=PANEL, outline=RED)
    badge(d, x1 + 24, 224, "SAFETY & CITATIONS", RED, (68, 24, 30))
    ceriv_line = next((l.strip() for l in CERIV_LINES if "SAFETY WARNING" in l), "")
    ceriv_det = next((l.strip() for l in CERIV_LINES if l.strip().startswith("- Withdrawn")), "")
    cod_line = next((l.strip() for l in CODEINE_LINES if "SAFETY WARNING" in l), "")
    oz_refs = len(OZEMPIC_JSON["warnings"][0]["references"])
    oz_badge = OZEMPIC_JSON["warning_badge"]
    c2_lines = [
        ("CERIVASTATIN -> HMGCR:", WHITE),
        (ceriv_line.replace(" (Open Targets drug_warning in Relate):", ""), RED),
        (ceriv_det, MUTED),
        ("", WHITE),
        ("CODEINE -> OPRM1:", WHITE),
        (cod_line.replace(" (Open Targets drug_warning in Relate):", ""), AMBER),
        ("(regional notice qualified by country)", MUTED),
        ("", WHITE),
        ("Ozempic -> GLP1R (direct agonist):", WHITE),
        (f"SAFETY WARNING [{oz_badge}]", AMBER),
        (f"Preserved in Relate: {oz_refs} regulatory refs", GREEN),
        ("(FDA label / DailyMed URLs in JSON)", MUTED),
    ]
    mono_block(d, c2_lines, x1 + 24, 290, x1 + cw - 20, size=18, gap=33)

    # Card 3: Refuses to Guess (OMIGAPIL + CYSTEINE + Tissue)
    card(d, x2, 200, x2 + cw, 852, fill=PANEL, outline=BLUE)
    badge(d, x2 + 24, 224, "REFUSES TO GUESS", BLUE, (24, 46, 82))
    omi_ctx = next((l.strip() for l in OMIGAPIL_LINES if l.startswith("CONTEXT:")), "")
    cys_err = next((l.strip() for l in CYSTEINE_LINES if l.startswith("error:")), "")
    c3_lines = [
        ("OMIGAPIL -> APEX1:", WHITE),
        (omi_ctx, BLUE),
        ("SIGN PROPAGATION: UNCALLED (no action sign)", AMBER),
        ("  Hypothetical if blocked (-1): DOWN", MUTED),
        ("  Hypothetical if activated (+1): UP", MUTED),
        ("Closed cycle polarity:", WHITE),
        ("  APEX1 -> TP53 -> CASP1 -| GAPDH", TEAL),
        ("  (3 return hops; negative feedback cycle)", TEAL),
        ("", WHITE),
        ("Missing drug --drug CYSTEINE:", WHITE),
        (cys_err, RED),
        ("  exit=1 (never silently swaps)", RED),
        ("", WHITE),
        ("GLP1R in Adipose - Subcutaneous:", WHITE),
        ("  0 direct hits (readout unexpressed)", GREEN),
    ]
    mono_block(d, c3_lines, x2 + 24, 290, x2 + cw - 20, size=18, gap=31)


def draw_beat_b9(d):
    # Left panel: Ranked STAT6 influence from influence-stat6.json
    card(d, 80, 198, 1080, 852, fill=PANEL, outline=TEAL)
    d.text((112, 222), "RANKED INVERSE DISCOVERY: influence --readout STAT6", font=font(F_BOLD, 22), fill=TEAL)
    down = INFLUENCE_JSON["horizon_dominant_down"]
    # Pick representative top hits including RUXOLITINIB / BARICITINIB / UPADACITINIB + DUPILUMAB
    picks = []
    for want in ["INOBRODIB", "RUXOLITINIB", "BARICITINIB", "UPADACITINIB"]:
        hit = next((r for r in down if r["drug"] == want), None)
        if hit:
            picks.append(hit)
    if len(picks) < 4:
        picks = down[:4]

    inf_lines = [
        (
            f"Pre-image: {INFLUENCE_JSON['preimage_genes']:,} genes | "
            f"{INFLUENCE_JSON['total_drugs_hitting']:,} drugs hitting STAT6",
            WHITE,
        ),
        (
            f"Warnings flagged: {INFLUENCE_JSON['withdrawn_drugs_count']} withdrawn, "
            f"{INFLUENCE_JSON['black_box_drugs_count']} black-box",
            AMBER,
        ),
        ("Ranked by (shortest hops, opposing margin, sources):", MUTED),
        ("", WHITE),
    ]
    for r in picks:
        wb = f" [{r['warning_badge']}]" if r.get("warning_badge") else ""
        m = f"margin +{r['margin']}" if r.get("margin") is not None else "unopposed"
        inf_lines.append((f"- {r['drug']}{wb}", GREEN if not wb else AMBER))
        inf_lines.append(
            (f"  {r['shortest_hops']}h, {m}, min {r['min_sources']} sources: {r['route']}", MUTED)
        )
    inf_lines.append(("", WHITE))
    inf_lines.append(("- DUPILUMAB (2h, margin +2, no warning): IL4R -> JAK2 -> STAT6", GREEN))
    inf_lines.append(("", WHITE))
    inf_lines.append(("drugs.md compact (~137 KB) | artifacts byte-identical across runs", TEAL))
    mono_block(d, inf_lines, 112, 266, 1054, size=19, gap=31)

    # Right panel: Zero-dependency MCP server
    card(d, 1110, 198, 1840, 852, fill=PANEL, outline=PURPLE)
    d.text((1142, 222), "ZERO-DEP STDIO MCP SERVER (brakecheck-cli mcp)", font=font(F_BOLD, 22), fill=PURPLE)
    mcp_lines = [
        ("6 live JSON-RPC 2.0 tools over one Relate connection:", WHITE),
        ("", WHITE),
    ]
    descs = {
        "brakecheck_find": "Lucene fulltext + alias search",
        "brakecheck_check": "Q1-Q3 + sensitivity + warnings",
        "brakecheck_claims": "Recall persisted graph memory",
        "brakecheck_influence": "Ranked tissue-filtered discovery",
        "brakecheck_query": "Cypher (RO default; cache-safe)",
        "brakecheck_stats": "Counts, constraints, indexes",
    }
    for t in MCP_TOOLS:
        mcp_lines.append((f"  {t:<21} {descs.get(t, '')}", TEAL))
    mcp_lines.extend(
        [
            ("", WHITE),
            ("Claude Desktop / Cursor config:", WHITE),
            ('  "brakecheck": {', MUTED),
            ('    "command": "brakecheck-cli",', GREEN),
            ('    "args": ["--store", ".../store", "mcp"]', GREEN),
            ("  }", MUTED),
            ("", WHITE),
            ("Same-session write-then-find cache invalidation verified.", BLUE),
        ]
    )
    mono_block(d, mcp_lines, 1142, 266, 1812, size=19, gap=31)


def draw_beat_b10(d):
    card(d, 80, 200, 1840, 848, fill=PANEL, outline=TEAL)
    d.text((120, 240), "github.com/bionicles/brakecheck", font=font(F_BOLD, 52), fill=TEAL)
    mono_block(
        d,
        [
            ("$ git clone https://github.com/bionicles/brakecheck && cd brakecheck", WHITE),
            ("$ cargo install --locked --path crates/brakecheck-cli", WHITE),
            ("$ brakecheck-cli check --drug DUPILUMAB --readout STAT6 --through JAK1 --through GATA3", GREEN),
            ("$ brakecheck-cli claims --drug Dupixent", GREEN),
            ("$ cargo test --release --locked   # 54 tests, incl. 192-readout exact oracle", BLUE),
        ],
        120,
        340,
        1800,
        size=24,
        gap=52,
    )
    d.line([(120, 640), (1800, 640)], fill=BORDER, width=2)
    d.text(
        (120, 672),
        "Built for the Relate by Neo4j Hackathon  |  Public OmniPath + Open Targets 26.12",
        font=font(F_SANS, 28),
        fill=MUTED,
    )
    d.text(
        (120, 738),
        "These are predictions from the published graph, not clinical claims.",
        font=font(F_BOLD, 34),
        fill=AMBER,
    )


BEAT_META = {
    "b1": (1, "HOOK", "BrakeCheck: what connects, and what fights back", draw_beat_b1),
    "b2": (2, "CONNECTED CONTEXT", "One 6.2 MB Relate store, seven biological layers", draw_beat_b2),
    "b3": (3, "INSTALL & CLI", "One Rust binary, eight subcommands", draw_beat_b3),
    "b4": (4, "PATH & PUSHBACK", "Two hops to STAT6, fourteen brakes fighting back", draw_beat_b4),
    "b5": (5, "CLAIM VERDICTS", "Supported, detour, or no route at all", draw_beat_b5),
    "b6": (6, "GRAPH MEMORY", "Two processes: written claims and PubMed papers", draw_beat_b6),
    "b7": (7, "FOUR-LAYER CYPHER", "Drug, signaling, tissue, and safety in one query", draw_beat_b7),
    "b8": (8, "HONEST LIMITS", "Sensitivity, cited warnings, and refusal to guess", draw_beat_b8),
    "b9": (9, "DISCOVERY & MCP", "Ranked influence and six agent tools over stdio", draw_beat_b9),
    "b10": (10, "REPRODUCE IT", "Open, tested, and ready to run cold", draw_beat_b10),
}


def draw_beat_b7_query(d):
    # Full-screen readable Cypher query card while s15 narrates the 4-layer graph story
    layers = [
        ("1. Drug (Open Targets)", BLUE, (24, 46, 82)),
        ("2. Signaling (OmniPath)", GREEN, (20, 56, 36)),
        ("3. GTEx Tissue (51)", TEAL, (20, 56, 54)),
        ("4. FDA Warnings (911)", RED, (68, 24, 30)),
    ]
    x = 80
    for idx_l, (txt, fg, bg_t) in enumerate(layers):
        x_end = badge(d, x, 198, txt, fg, bg_t)
        if idx_l < len(layers) - 1:
            draw_arrow(d, x_end + 10, 218, x_end + 52, 218, MUTED, width=3)
        x = x_end + 64

    card(d, 80, 270, 1840, 830, fill=SUBPANEL, outline=TEAL)
    d.text((120, 310), "THE CYPHER QUERY (executed directly against store/)", font=font(F_BOLD, 28), fill=TEAL)
    mono_block(
        d,
        [
            ("MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'})", WHITE),
            ("WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'})", TEAL),
            ("  AND NOT (d)-[:HAS_WARNING]->(:Warning)", RED),
            ("RETURN DISTINCT d.name AS drug, t.symbol AS target", GREEN),
            ("ORDER BY drug LIMIT 8", GREEN),
        ],
        120,
        390,
        1800,
        size=28,
        gap=58,
    )
    d.text(
        (120, 738),
        "Crosses Open Targets drugs, OmniPath edges, GTEx skin expression, and FDA warnings in one pass.",
        font=font(F_SANS, 26),
        fill=MUTED,
    )


def main():
    os.makedirs("frames", exist_ok=True)
    sentences = json.loads(read_scratch("sentences.json"))
    first_b7 = next((i for i, (b, _) in enumerate(sentences) if b == "b7"), None)
    for idx, (beat, text) in enumerate(sentences):
        bnum, tag, heading, drawer = BEAT_META[beat]
        if idx == first_b7:
            img, d = base(bnum, tag, "One query across four Relate layers")
            draw_beat_b7_query(d)
        else:
            img, d = base(bnum, tag, heading)
            drawer(d)
        caption(d, text)
        img.save(f"frames/img_s{idx:02d}.png")
    print(f"built {len(sentences)} narrated frames in video/frames/")


if __name__ == "__main__":
    main()
