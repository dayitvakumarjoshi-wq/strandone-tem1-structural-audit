import os
from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

BASE = Path.cwd()
if not (BASE / "results" / "stage2_master_audit.csv").exists():
    BASE = Path(os.environ["APPDATA"]) / "agent-scientist-desktop" / "data" / "workspace" / "strandone_tem1_audit"

# Theme palette (Dark Scientific / Boltzmann-inspired)
BG_DARK = RGBColor(11, 17, 32)       # #0B1120
CARD_BG = RGBColor(22, 32, 50)       # #162032
CARD_ALT = RGBColor(30, 41, 59)      # #1E293B
BORDER = RGBColor(51, 65, 85)        # #334155
ACCENT_PURP = RGBColor(139, 92, 246) # #8B5CF6
ACCENT_CYAN = RGBColor(56, 189, 248) # #38BDF8
ACCENT_ROSE = RGBColor(244, 63, 94)  # #F43F5E
ACCENT_GRN = RGBColor(16, 185, 129)  # #10B981
ACCENT_AMB = RGBColor(245, 158, 11)  # #F59E0B
TXT_WHITE = RGBColor(248, 250, 252)  # #F8FAFC
TXT_MUTED = RGBColor(148, 163, 184)  # #94A3B8
WHITE = RGBColor(255, 255, 255)
FONT = "Calibri"


def set_slide_bg(slide, color=BG_DARK):
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, slide_num, kicker, title):
    # Top kicker
    tb_k = slide.shapes.add_textbox(Inches(0.5), Inches(0.20), Inches(10.5), Inches(0.28))
    tf_k = tb_k.text_frame
    tf_k.word_wrap = True
    tf_k.margin_left = tf_k.margin_top = tf_k.margin_right = tf_k.margin_bottom = 0
    p_k = tf_k.paragraphs[0]
    p_k.text = kicker.upper()
    p_k.font.name = FONT
    p_k.font.size = Pt(10.5)
    p_k.font.bold = True
    p_k.font.color.rgb = ACCENT_CYAN

    # Main slide title
    tb_t = slide.shapes.add_textbox(Inches(0.5), Inches(0.45), Inches(11.5), Inches(0.50))
    tf_t = tb_t.text_frame
    tf_t.word_wrap = True
    tf_t.margin_left = tf_t.margin_top = tf_t.margin_right = tf_t.margin_bottom = 0
    p_t = tf_t.paragraphs[0]
    p_t.text = title
    p_t.font.name = FONT
    p_t.font.size = Pt(24)
    p_t.font.bold = True
    p_t.font.color.rgb = TXT_WHITE

    # Accent divider line
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.5), Inches(0.98), Inches(12.33), Inches(0.03))
    bar.fill.solid()
    bar.fill.fore_color.rgb = ACCENT_PURP
    bar.line.fill.background()

    # Footer
    tb_f = slide.shapes.add_textbox(Inches(0.5), Inches(7.16), Inches(10.0), Inches(0.24))
    tf_f = tb_f.text_frame
    tf_f.margin_left = tf_f.margin_top = tf_f.margin_right = tf_f.margin_bottom = 0
    p_f = tf_f.paragraphs[0]
    p_f.text = "Project StrandOne  |  E. coli TEM-1 \u03b2-Lactamase (1BTL) Structural Audit  |  SciSprint 2026"
    p_f.font.name = FONT
    p_f.font.size = Pt(9.5)
    p_f.font.color.rgb = TXT_MUTED

    tb_n = slide.shapes.add_textbox(Inches(11.6), Inches(7.16), Inches(1.23), Inches(0.24))
    tf_n = tb_n.text_frame
    tf_n.margin_left = tf_n.margin_top = tf_n.margin_right = tf_n.margin_bottom = 0
    p_n = tf_n.paragraphs[0]
    p_n.text = f"{slide_num} / 10"
    p_n.alignment = PP_ALIGN.RIGHT
    p_n.font.name = FONT
    p_n.font.size = Pt(9.5)
    p_n.font.bold = True
    p_n.font.color.rgb = ACCENT_CYAN


def add_card(slide, left, top, width, height, title=None, bullets=None, accent=ACCENT_PURP, fill_color=CARD_BG, body_size=13.0):
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    box.adjustments[0] = 0.04
    box.fill.solid()
    box.fill.fore_color.rgb = fill_color
    box.line.color.rgb = BORDER
    box.line.width = Pt(1.0)

    # Top accent strip
    strip = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left + 0.12), Inches(top + 0.02), Inches(width - 0.24), Inches(0.05))
    strip.fill.solid()
    strip.fill.fore_color.rgb = accent
    strip.line.fill.background()

    y_cur = top + 0.14
    if title:
        tb_h = slide.shapes.add_textbox(Inches(left + 0.18), Inches(y_cur), Inches(width - 0.36), Inches(0.34))
        tf_h = tb_h.text_frame
        tf_h.word_wrap = True
        tf_h.margin_left = tf_h.margin_top = tf_h.margin_right = tf_h.margin_bottom = 0
        p = tf_h.paragraphs[0]
        p.text = title
        p.font.name = FONT
        p.font.size = Pt(14.5)
        p.font.bold = True
        p.font.color.rgb = accent
        y_cur += 0.36

    if bullets:
        tb_b = slide.shapes.add_textbox(Inches(left + 0.18), Inches(y_cur), Inches(width - 0.36), Inches(height - (y_cur - top) - 0.12))
        tf_b = tb_b.text_frame
        tf_b.word_wrap = True
        tf_b.margin_left = tf_b.margin_top = tf_b.margin_right = tf_b.margin_bottom = 0
        for idx, item in enumerate(bullets):
            p = tf_b.paragraphs[0] if idx == 0 else tf_b.add_paragraph()
            p.space_after = Pt(6)
            if isinstance(item, tuple):
                lead, rest = item
                r1 = p.add_run()
                r1.text = f"\u2022 {lead}: "
                r1.font.name = FONT
                r1.font.size = Pt(body_size)
                r1.font.bold = True
                r1.font.color.rgb = TXT_WHITE

                r2 = p.add_run()
                r2.text = rest
                r2.font.name = FONT
                r2.font.size = Pt(body_size)
                r2.font.color.rgb = TXT_MUTED
            else:
                r = p.add_run()
                r.text = f"\u2022 {item}"
                r.font.name = FONT
                r.font.size = Pt(body_size)
                r.font.color.rgb = TXT_WHITE
    return box


def add_kpi_card(slide, left, top, width, height, value, label, accent=ACCENT_CYAN):
    box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    box.adjustments[0] = 0.08
    box.fill.solid()
    box.fill.fore_color.rgb = CARD_BG
    box.line.color.rgb = accent
    box.line.width = Pt(1.5)

    tb = slide.shapes.add_textbox(Inches(left + 0.12), Inches(top + 0.12), Inches(width - 0.24), Inches(height - 0.24))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_top = tf.margin_right = tf.margin_bottom = 0

    p1 = tf.paragraphs[0]
    p1.text = value
    p1.alignment = PP_ALIGN.CENTER
    p1.font.name = FONT
    p1.font.size = Pt(24)
    p1.font.bold = True
    p1.font.color.rgb = accent

    p2 = tf.add_paragraph()
    p2.text = label
    p2.alignment = PP_ALIGN.CENTER
    p2.space_before = Pt(3)
    p2.font.name = FONT
    p2.font.size = Pt(11)
    p2.font.color.rgb = TXT_WHITE


def add_framed_image(slide, img_path: Path, left, top, width, height, placeholder_text="Image missing"):
    frame = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    frame.adjustments[0] = 0.03
    frame.fill.solid()
    frame.fill.fore_color.rgb = WHITE if img_path.exists() else CARD_ALT
    frame.line.color.rgb = BORDER
    frame.line.width = Pt(1.25)

    if not img_path.exists():
        tb = slide.shapes.add_textbox(Inches(left + 0.2), Inches(top + height / 2 - 0.35), Inches(width - 0.4), Inches(0.7))
        tf = tb.text_frame
        tf.word_wrap = True
        p = tf.paragraphs[0]
        p.text = placeholder_text
        p.alignment = PP_ALIGN.CENTER
        p.font.name = FONT
        p.font.size = Pt(12)
        p.font.color.rgb = TXT_MUTED
        return

    with Image.open(img_path) as im:
        iw, ih = im.size
    pad = 0.10
    max_w = width - 2 * pad
    max_h = height - 2 * pad
    scale = min(max_w / iw, max_h / ih)
    final_w = iw * scale
    final_h = ih * scale
    img_left = left + (width - final_w) / 2.0
    img_top = top + (height - final_h) / 2.0
    slide.shapes.add_picture(str(img_path), Inches(img_left), Inches(img_top), width=Inches(final_w), height=Inches(final_h))


def style_cell(cell, text, size=11.5, bold=False, color=TXT_WHITE, bg=CARD_BG, align=PP_ALIGN.LEFT):
    cell.fill.solid()
    cell.fill.fore_color.rgb = bg
    cell.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf = cell.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.10)
    tf.margin_right = Inches(0.10)
    tf.margin_top = Inches(0.06)
    tf.margin_bottom = Inches(0.06)
    p = tf.paragraphs[0]
    p.text = text
    p.alignment = align
    p.font.name = FONT
    p.font.size = Pt(size)
    p.font.bold = bold
    p.font.color.rgb = color


def build_deck():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # =========================================================================
    # SLIDE 1: TITLE & EXECUTIVE HOOK
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_slide_bg(s1)

    # Left vertical accent bar
    vbar = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.5), Inches(0.85), Inches(0.10), Inches(3.25))
    vbar.fill.solid()
    vbar.fill.fore_color.rgb = ACCENT_PURP
    vbar.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.82), Inches(0.85), Inches(11.8), Inches(0.35))
    p = tb.text_frame.paragraphs[0]
    p.text = "SCISPRINT 2026  |  AGENT SCIENTIST HACKATHON SERIES  |  TEAM STRANDONE"
    p.font.name = FONT
    p.font.size = Pt(12.5)
    p.font.bold = True
    p.font.color.rgb = ACCENT_CYAN

    tb = s1.shapes.add_textbox(Inches(0.82), Inches(1.28), Inches(11.8), Inches(1.55))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "Auditing Structure-Based Drug-Pocket Tools Against 5,985 Experimental Mutations in E. coli TEM-1 \u03b2-Lactamase"
    p.font.name = FONT
    p.font.size = Pt(34)
    p.font.bold = True
    p.font.color.rgb = TXT_WHITE

    tb = s1.shapes.add_textbox(Inches(0.82), Inches(3.05), Inches(11.4), Inches(0.95))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = (
        "An end-to-end hybrid structural benchmark combining Boltzmann Labs' Agent Scientist (PLIP 3.0.1 on 1FQG/1PZO), "
        "P2Rank/PrankWeb (1BTL), and 3D buriedness against Jacquier 2013 & Stiffler 2015 Deep Mutational Scanning landscapes."
    )
    p.font.name = FONT
    p.font.size = Pt(15.5)
    p.font.color.rgb = TXT_MUTED

    # 4 Headline KPI cards
    kpis = [
        ("5,985", "Verified Mutations\n(100.0% Mapped to 1BTL)", ACCENT_CYAN),
        ("95.3%", "PLIP 1FQG Severe LoF\nPrecision (p = 6.0e-43)", ACCENT_ROSE),
        ("0.754", "Global ROC-AUC\n3D Buriedness vs. 0.564 Pocket", ACCENT_PURP),
        ("61.4%", "Cryptic Allosteric Site 301\nLoF Rate (Escape Liability)", ACCENT_AMB),
    ]
    for i, (val, lbl, col) in enumerate(kpis):
        add_kpi_card(s1, 0.50 + i * 3.14, 4.45, 2.90, 1.48, val, lbl, accent=col)

    # Bottom metadata strip
    tb = s1.shapes.add_textbox(Inches(0.5), Inches(6.45), Inches(12.33), Inches(0.60))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "Author: Dayitva Kumar Joshi (Team StrandOne)  |  Structures: PDB 1BTL (Apo), 1FQG (Penicillin G), 1PZO (CBT Allosteric)"
    p.font.name = FONT
    p.font.size = Pt(12)
    p.font.color.rgb = TXT_WHITE
    p2 = tf.add_paragraph()
    p2.text = "Benchmarks: ProteinGym BLAT_ECOLX_Jacquier_2013 (n=989) & BLAT_ECOLX_Stiffler_2015 (n=4,996)"
    p2.font.name = FONT
    p2.font.size = Pt(11)
    p2.font.color.rgb = TXT_MUTED

    # =========================================================================
    # SLIDE 2: PROBLEM STATEMENT & CLINICAL RELEVANCE
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    set_slide_bg(s2)
    add_header(s2, 2, "Problem Statement & Relevance", "Do Static Drug-Pocket Tools Actually Predict Whole-Enzyme Resistance?")

    add_card(
        s2, 0.50, 1.22, 6.00, 5.65,
        title="Clinical & Computational Challenge",
        accent=ACCENT_ROSE,
        body_size=13.5,
        bullets=[
            ("High-Priority AMR Model", "E. coli TEM-1 \u03b2-lactamase hydrolyzes penicillins and evolves into Extended-Spectrum (ESBL) and Inhibitor-Resistant (IRT) clinical variants through point mutations."),
            ("Routine Reliance on Pocket Tools", "Drug-discovery and AMR pipelines routinely run ligand-contact profilers (PLIP) and binding-pocket detectors (P2Rank) on single crystal structures to flag vulnerable or resistance-prone sites."),
            ("The Unaudited Gap", "Pocket predictors inspect only the binding cleft (~5\u201310% of the enzyme), leaving unclear how well they predict global mutational fitness, allosteric escape, or distal stabilizing mutations."),
            ("Why Deep Mutational Scanning (DMS)", "Two independent saturation assays (5,985 single mutants) allow an exact, zero-guesswork ground-truth audit of every structural predictor."),
        ],
    )

    add_card(
        s2, 6.80, 1.22, 6.03, 1.72,
        title="Question 1 \u2014 Precision vs. Whole-Enzyme Coverage",
        accent=ACCENT_CYAN,
        body_size=12.8,
        bullets=[
            "How accurately do PLIP drug contacts and P2Rank Pocket 1 flag severe loss-of-function (LoF) mutations compared to whole-protein 3D buriedness and catalytic proximity?",
        ],
    )
    add_card(
        s2, 6.80, 3.18, 6.03, 1.72,
        title="Question 2 \u2014 Active-Site vs. Allosteric Escape Risk",
        accent=ACCENT_PURP,
        body_size=12.8,
        bullets=[
            "Are mutations in TEM-1's cryptic allosteric pocket (1PZO Site 301) more mutationally tolerant than direct Penicillin G contacts (1FQG), creating a lower evolutionary barrier to resistance?",
        ],
    )
    add_card(
        s2, 6.80, 5.14, 6.03, 1.72,
        title="Question 3 \u2014 Clinical AMR Blind Spots",
        accent=ACCENT_AMB,
        body_size=12.8,
        bullets=[
            "Which classic clinical variants (R244S, G238S, M69L, R164S, E104K, M182T, E240K) are caught by static pocket tools\u2014and which evade them entirely?",
        ],
    )

    # =========================================================================
    # SLIDE 3: RESEARCH OBJECTIVES & DATA ARCHITECTURE
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    set_slide_bg(s3)
    add_header(s3, 3, "Research Design", "Objectives & Multi-Structure Experimental Architecture")

    objs = [
        ("Objective 1: 100% Hygiene", "Reconcile UniProt P62593 DMS tables with PDB 1BTL Ambler numbering without dropping C-terminal resistance sites or background polymorphisms.", ACCENT_CYAN),
        ("Objective 2: Tool Audit", "Benchmark Boltzmann PLIP (1FQG/1PZO), P2Rank/PrankWeb (1BTL), active-site distance, and 3D buriedness across 5,985 experimental mutations.", ACCENT_PURP),
        ("Objective 3: Clinical Map", "Quantify precision, ROC-AUC, and mechanistic blind spots across 7 canonical clinical ESBL/IRT resistance variants.", ACCENT_GRN),
    ]
    for i, (t, b, col) in enumerate(objs):
        add_card(s3, 0.50 + i * 4.18, 1.20, 3.96, 1.85, title=t, accent=col, body_size=12.5, bullets=[b])

    add_card(
        s3, 0.50, 3.30, 6.00, 3.58,
        title="3D Structural Anchors (RCSB PDB)",
        accent=ACCENT_PURP,
        body_size=13.0,
        bullets=[
            ("PDB 1BTL (Primary Apo Reference)", "1.80 \u00c5 X-ray crystal structure of E. coli TEM-1 (Chain A, 263 residues, Ambler 26\u2013290). Used for geometry, buriedness, and P2Rank pocket prediction."),
            ("PDB 1FQG (Holo Active-Site Control)", "Penicillin G (PNM) covalently bound acyl-enzyme intermediate. Profiled via Boltzmann PLIP 3.0.1 (10 direct active-site contact residues)."),
            ("PDB 1PZO (Allosteric Control)", "Bound to non-competitive inhibitor CBT across two sites: active-adjacent Site 300 (5 res) and cryptic allosteric Site 301 (6 res)."),
        ],
    )

    add_card(
        s3, 6.80, 3.30, 6.03, 3.58,
        title="Experimental Ground Truth (ProteinGym DMS)",
        accent=ACCENT_CYAN,
        body_size=13.0,
        bullets=[
            ("Jacquier et al. 2013 (n = 989)", "Amoxicillin MIC-based fitness assay across single-point TEM-1 substitutions (37.5% severe LoF at score < -1.0)."),
            ("Stiffler et al. 2015 (n = 4,996)", "Near-complete ampicillin saturation mutagenesis across all 263 mature residues (51.7% severe LoF at score < -1.0)."),
            ("Cross-Assay Statistical Rigor", "Every structural predictor evaluated independently on both datasets via Spearman \u03c1, Pearson r, two-sided Mann-Whitney U, and ROC-AUC."),
        ],
    )

    # =========================================================================
    # SLIDE 4: DATA HYGIENE BREAKTHROUGH
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    set_slide_bg(s4)
    add_header(s4, 4, "Methodology & Data Hygiene", "Three Alignment Traps Resolved for 100.0% Sequence-to-Structure Coverage")

    add_card(
        s4, 0.50, 1.25, 3.95, 4.45,
        title="1. Ambler Gaps (239 & 253)",
        accent=ACCENT_ROSE,
        body_size=13.0,
        bullets=[
            ("The Trap", "Class A \u03b2-lactamase Ambler numbering skips positions 239 and 253. Naive UniProt (+2) offset misaligns 18.6% of the C-terminus."),
            ("The Fix", "Sequential Chain A alignment maps UniProt 24\u2013286 cleanly across all three offset regimes (+2, +3, +4) onto 1BTL Ambler 26\u2013290."),
            ("Impact", "Preserves high-value C-terminal clinical sites including E240K and R244S."),
        ],
    )

    add_card(
        s4, 4.68, 1.25, 3.95, 4.45,
        title="2. 1BTL TEM-116 Polymorphisms",
        accent=ACCENT_AMB,
        body_size=13.0,
        bullets=[
            ("The Trap", "Exact WT-residue verification flagged 48 mismatched rows at CSV positions 82 and 182, initially appearing like a parsing bug."),
            ("Biological Discovery", "PDB 1BTL carries natural TEM-116 background variants V84I (Ambler 84) and A184V (Ambler 184) relative to canonical TEM-1 (P62593)."),
            ("The Fix", "Live /steer directive mapped all 48 rows sequentially with pdb_polymorphism=True \u2192 5,985 / 5,985 (100.0%)."),
        ],
    )

    add_card(
        s4, 8.86, 1.25, 3.97, 4.45,
        title="3. Cross-PDB PLIP Normalization",
        accent=ACCENT_GRN,
        body_size=13.0,
        bullets=[
            ("The Trap", "Boltzmann PLIP reported a Penicillin G salt bridge at ARG243 in 1FQG, whereas 1BTL and 1PZO number that residue ARG244."),
            ("Root Cause", "PDB 1FQG omits the canonical Ambler 239 gap, shifting downstream numbering by -1."),
            ("The Fix", "Residue-identity verifier normalized 1FQG ARG243 \u2192 Ambler ARG244 (+1 shift), rescuing R244S in the clinical audit."),
        ],
    )

    add_card(
        s4, 0.50, 5.92, 12.33, 1.00,
        title=None,
        accent=ACCENT_CYAN,
        fill_color=CARD_ALT,
        body_size=13.2,
        bullets=[
            ("Takeaway for Reproducible AI Science", "Automated bioinformatic pipelines fail silently on PDB numbering conventions unless verified residue-by-residue; resolving all three traps yielded 100.0% mapped experimental rows with zero silent drops."),
        ],
    )

    # =========================================================================
    # SLIDE 5: AGENT SCIENTIST WORKFLOW & SCREENSHOTS
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    set_slide_bg(s5)
    add_header(s5, 5, "Agent Scientist Utilisation (Hybrid Cloud + Local)", "Orchestrating Boltzmann Tools with Live Human-in-the-Loop Steering")

    add_card(
        s5, 0.50, 1.20, 6.05, 5.72,
        title="Three-Stage Agentic Execution Loop",
        accent=ACCENT_PURP,
        body_size=12.8,
        bullets=[
            ("Stage 1 \u2014 Autonomous Discovery & Baseline", "Agent Scientist queried tool schemas (boltzmann_find_tool), caught retired MolProbity before submission, aligned 1BTL, and generated the Stage 1 distance-vs-fitness baseline."),
            ("Live /steer Scientific Override", "When Agent Scientist paused on the 48 V84I/A184V mismatches, a live /steer command injected domain knowledge of TEM-116 polymorphisms to achieve 100% mapping."),
            ("Stage 2 \u2014 Boltzmann Cloud PLIP Execution", "Cleaned 1BTL_clean.pdb (<256 KiB), executed boltzmann_upload, boltzmann_submit, boltzmann_status, and boltzmann_download for PLIP 3.0.1 on 1FQG & 1PZO (plip_reports.zip)."),
            ("Zero-Hallucination Credit Governance", "When cloud P2Rank and EasIFA-2 hit 'Insufficient credits', Agent Scientist halted cleanly with zero fabrication; we shifted benchmarking to local Python 3.12 + PrankWeb at $0."),
        ],
    )

    # Screenshot slot 1 (auto-loads if user places screenshot1.png/jpg in results/screenshots/)
    ss_dir = BASE / "results" / "screenshots"
    ss1 = next(iter(sorted(ss_dir.glob("screenshot1.*"))), Path("missing")) if ss_dir.exists() else Path("missing")
    ss2 = next(iter(sorted(ss_dir.glob("screenshot2.*"))), Path("missing")) if ss_dir.exists() else Path("missing")

    add_framed_image(
        s5, ss1, 6.80, 1.20, 6.03, 2.74,
        placeholder_text="[Insert Screenshot 1 in PowerPoint]\nAgent Scientist Live /steer Override (TEM-116 V84I/A184V)\n(Use Agent Scientist Dashboard.jpg)",
    )
    add_framed_image(
        s5, ss2, 6.80, 4.18, 6.03, 2.74,
        placeholder_text="[Insert Screenshot 2 in PowerPoint]\nBoltzmann Cloud PLIP Execution & Verified Output\n(Use Agent Scientist Dashboard_3.png or _5.jpg)",
    )

    # =========================================================================
    # SLIDE 6: TOOL GOVERNANCE & PROVENANCE TABLE
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    set_slide_bg(s6)
    add_header(s6, 6, "Reproducibility & Scientific Integrity", "Transparent Tool Provenance Across Cloud & Local Compute")

    rows, cols = 6, 4
    tbl_shape = s6.shapes.add_table(rows, cols, Inches(0.50), Inches(1.22), Inches(12.33), Inches(4.35))
    tbl = tbl_shape.table
    tbl.columns[0].width = Inches(2.55)
    tbl.columns[1].width = Inches(2.45)
    tbl.columns[2].width = Inches(4.78)
    tbl.columns[3].width = Inches(2.55)

    headers = ["Tool / Feature", "Execution Engine", "Target & Verified Output", "Audit Status"]
    for c, h in enumerate(headers):
        style_cell(tbl.cell(0, c), h, size=12.5, bold=True, color=TXT_WHITE, bg=ACCENT_PURP, align=PP_ALIGN.LEFT)

    data_rows = [
        ("PLIP 3.0.1 (plip_agent)", "Boltzmann Cloud\n(Agent Scientist)", "1FQG Penicillin G (10 res, 15 records) & 1PZO CBT (Site 300: 5 res; Cryptic Site 301: 6 res)", "Completed & Verified\n(XML parsed)"),
        ("P2Rank / PrankWeb", "PrankWeb v4 HMM\n(Open P2Rank engine)", "1BTL Apo Pocket 1: Score 12.64, Prob 0.679, 14 residues (incl. Ser70, E104, R244)", "Completed & Verified\n(structure.cif_residues.csv)"),
        ("3D Geometry & Buriedness", "Local Python 3.12\n(NumPy / SciPy)", "263/263 residues: Ser70 C\u03b1 distance, active-site centroid, 10 \u00c5 C\u03b1 neighbor density", "Completed & Verified\n($0 local compute)"),
        ("MolProbity", "Boltzmann Tool Catalog", "Planned crystal-structure validation check prior to pocket prediction", "Permanently Retired\n(Honestly omitted)"),
        ("EasIFA-2 (easifa2_agent)", "Boltzmann Cloud\n(Receipt 1797961386812)", "Catalytic-site prediction on 1BTL_clean.pdb (halted at credit-check before submit)", "Credit-Gated (19.15 left)\n(Zero fabrication)"),
    ]
    for r_idx, row_vals in enumerate(data_rows, start=1):
        bg = CARD_BG if r_idx % 2 == 1 else CARD_ALT
        status_col = ACCENT_GRN if "Completed" in row_vals[3] else ACCENT_AMB
        for c_idx, val in enumerate(row_vals):
            col_txt = status_col if c_idx == 3 else (TXT_WHITE if c_idx == 0 else TXT_MUTED)
            style_cell(tbl.cell(r_idx, c_idx), val, size=11.5, bold=(c_idx in (0, 3)), color=col_txt, bg=bg)

    add_card(
        s6, 0.50, 5.78, 12.33, 1.15,
        title="Why Hybrid Governance Strengthens This Audit",
        accent=ACCENT_GRN,
        body_size=12.8,
        bullets=[
            "Every statistic in this deck is computed deterministically from raw files (plip_reports.zip, structure.cif_residues.csv, 1BTL_clean.pdb, ProteinGym CSVs) with zero synthetic placeholders and 19.15 Boltzmann credits preserved.",
        ],
    )

    # =========================================================================
    # SLIDE 7: BASELINE FINDING (STAGE 1 PLOT)
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    set_slide_bg(s7)
    add_header(s7, 7, "Stage 1 Baseline Result", "Active-Site Proximity Strongly Correlates With Fitness\u2014With Wide Scatter")

    add_framed_image(
        s7, BASE / "results" / "stage1_distance_vs_fitness.png",
        0.50, 1.18, 7.95, 5.75,
        placeholder_text="results/stage1_distance_vs_fitness.png",
    )

    add_card(
        s7, 8.68, 1.18, 4.15, 5.75,
        title="Verified Full-Dataset Baseline",
        accent=ACCENT_CYAN,
        body_size=12.8,
        bullets=[
            ("Stiffler 2015 (n = 4,996)", "Distance to Ser70 C\u03b1 achieves Spearman \u03c1 = +0.4072 (p = 6.47e-199), Pearson r = +0.4078, severe-LoF ROC-AUC = 0.7006."),
            ("Jacquier 2013 (n = 989)", "Replicates cleanly: Spearman \u03c1 = +0.3629 (p = 3.77e-32), Pearson r = +0.3919, ROC-AUC = 0.6824."),
            ("The Key Clue in the Scatter", "Scores collapse sharply within 10 \u00c5 of catalytic Ser70, yet severe loss-of-function mutations still persist at 15\u201325 \u00c5 away."),
            ("Next Question", "What explains those distal failures\u2014cryptic pockets, or global hydrophobic core buriedness?"),
        ],
    )

    # =========================================================================
    # SLIDE 8: CORE DISCOVERY — THE POCKET-TOOL PARADOX (STAGE 2 PLOT)
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    set_slide_bg(s8)
    add_header(s8, 8, "Stage 2 Core Discovery", "The Pocket-Tool Paradox: Extreme Precision Inside Narrow Footprints")

    add_framed_image(
        s8, BASE / "results" / "stage2_tool_benchmark.png",
        0.50, 1.15, 12.33, 4.18,
        placeholder_text="results/stage2_tool_benchmark.png",
    )

    cards_s8 = [
        ("1. Pocket Tools: High Precision, Low AUC",
         "PLIP 1FQG hits 95.3% LoF (Stiffler, p=6.0e-43) & 91.4% (Jacquier); P2Rank Pocket 1 hits 80.5%\u2014yet global AUC stays 0.533\u20130.564 due to narrow footprint.",
         ACCENT_ROSE),
        ("2. 3D Buriedness Wins Globally",
         "10 \u00c5 C\u03b1 neighbor density is the #1 single predictor (Stiffler AUC=0.754, \u03c1=-0.496, p=5.3e-309; Jacquier AUC=0.706): folding dominates fitness.",
         ACCENT_CYAN),
        ("3. Cryptic Allosteric Escape Risk",
         "1PZO Cryptic Site 301 is far more tolerant (61.4% LoF, p=7.45e-3) than PenG contacts (95.3%), quantifying lower barriers to allosteric resistance.",
         ACCENT_PURP),
    ]
    for i, (t, b, col) in enumerate(cards_s8):
        add_card(s8, 0.50 + i * 4.18, 5.46, 3.96, 1.54, title=t, accent=col, body_size=11.4, bullets=[b])

    # =========================================================================
    # SLIDE 9: CLINICAL AMR AUDIT & BLIND SPOTS (STAGE 3 HERO PLOT)
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    set_slide_bg(s9)
    add_header(s9, 9, "Clinical Translation", "Seven-Variant AMR Audit Exposes Static Single-Structure Blind Spots")

    add_framed_image(
        s9, BASE / "results" / "stage3_vulnerability_landscape.png",
        0.50, 1.15, 12.33, 4.18,
        placeholder_text="results/stage3_vulnerability_landscape.png",
    )

    cards_s9 = [
        ("R244S: Caught by Every Layer",
         "Rescued by fixing the Ambler 239 gap (1FQG R243\u2192R244). Flagged by PLIP 1FQG+1PZO, P2Rank (0.495), & Bur10A (26); collapses (-3.32 / -1.36).",
         ACCENT_GRN),
        ("M182T: Epistatic Core Blind Spot",
         "Neutral alone (+0.00 / +0.02) and invisible to pocket tools (P2Rank 0.010, PLIP No), yet sits deeply buried (21 nb) as global stabilizer for G238S.",
         ACCENT_CYAN),
        ("ESBL Rim Remodeling Missed",
         "Outer-rim variants E104K, R164S, and E240K (+0.50 Jacquier) sit 12\u201313 \u00c5 out with zero PLIP PenG contacts\u2014requiring multi-substrate modeling.",
         ACCENT_AMB),
    ]
    for i, (t, b, col) in enumerate(cards_s9):
        add_card(s9, 0.50 + i * 4.18, 5.46, 3.96, 1.54, title=t, accent=col, body_size=11.4, bullets=[b])

    # =========================================================================
    # SLIDE 10: KEY FINDINGS & FUTURE SCOPE
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    set_slide_bg(s10)
    add_header(s10, 10, "Conclusions & Roadmap", "Key Takeaways for Structure-Guided AMR Prediction & Future Scope")

    add_card(
        s10, 0.50, 1.22, 6.00, 4.55,
        title="Four Quantitative Conclusions",
        accent=ACCENT_CYAN,
        body_size=13.0,
        bullets=[
            ("Pair Pocket Tools With Core Stability", "PLIP (95.3% LoF) and P2Rank (80.5% LoF) excel as high-precision active-site filters, but must be paired with 3D buriedness (AUC 0.754) for whole-enzyme risk scoring."),
            ("Quantify Allosteric Resistance Early", "Cryptic allosteric pockets (1PZO Site 301, 61.4% LoF) tolerate significantly more substitutions than catalytic clefts\u2014flagging resistance liability pre-clinically."),
            ("Residue Hygiene Is Non-Negotiable", "Fixing Ambler gaps (239/253) and TEM-116 polymorphisms (V84I/A184V) prevented silent loss of 18.6% of C-terminal variants including R244S."),
            ("Hybrid Agentic Execution Scales", "Combining Boltzmann cloud tools with deterministic local Python delivered 100% file-backed reproducibility while conserving credits."),
        ],
    )

    add_card(
        s10, 6.80, 1.22, 6.03, 4.55,
        title="Future Scope & Next Experiments",
        accent=ACCENT_PURP,
        body_size=13.0,
        bullets=[
            ("1. Complete EasIFA-2 Catalytic Scoring", "Submit pre-uploaded 1BTL_clean.pdb (receipt 1797961386812) to test deep-learning catalytic-site prediction against PLIP and DMS."),
            ("2. Add Thermodynamic \u0394\u0394G Stability", "Integrate FoldX / Rosetta \u0394\u0394G and double-mutant epistasis modeling to capture buried global suppressors like M182T + G238S."),
            ("3. Multi-Drug Holo Ensemble Profiling", "Run PLIP across cefotaxime, ceftazidime, and avibactam complexes to capture substrate-switching ESBL rim sites (E104K, R164S, E240K)."),
            ("4. Cross-Family Generalization", "Deploy the StrandOne audit pipeline onto clinical Class A/D carbapenemases (KPC-2, CTX-M-15, OXA-48)."),
        ],
    )

    add_card(
        s10, 0.50, 5.96, 12.33, 0.98,
        title=None,
        accent=ACCENT_GRN,
        fill_color=CARD_ALT,
        body_size=12.0,
        bullets=[
            ("Verified Artifacts", "stage2_master_audit.csv (5,985 rows)  |  STRANDONE_FINAL_REPORT.md  |  stage1/2/3 figures  |  stage2_benchmark.py & stage3_finalize.py  |  Team StrandOne (SciSprint 2026)"),
        ],
    )

    out_path = BASE / "results" / "StrandOne_SciSprint2026_Deck.pptx"
    prs.save(out_path)
    size_mb = out_path.stat().st_size / (1024 * 1024)
    print(f"DECK GENERATED SUCCESSFULLY: {out_path}")
    print(f"Total slides: {len(prs.slides)} | File size: {size_mb:.2f} MB (limit: 10.00 MB)")


if __name__ == "__main__":
    build_deck()
