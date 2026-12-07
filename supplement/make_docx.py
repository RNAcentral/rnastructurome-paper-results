#!/usr/bin/env python3
# Builds supplement.docx (Supplementary Figs. S1-S4 with legend, methods and results); needs python-docx
import os, re
from docx import Document
from docx.shared import Cm, Pt

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..")

# each figure: title, images (path, width in cm), legend, methods, results; *x* italic, **x** bold
FIGURES = [
    ("Supplementary Fig. S1 | The pipeline writes the outputs of a finished analysis for every transcript",
     [(os.path.join(TOP, "s1_outputs", "outputs.png"), 16.5)],
     ["Outputs as written by the pipeline for one RNA, human 7SL RNA (RN7SL1, URS000024083D_9606; 00063, DMS in vivo). "
      "**a**, IGV view in transcript coordinates of the reactivity and Shannon entropy tracks (BigWig) and the base pairs of the rf-fold structure (.bp), "
      "coloured by pair probability: grey 0–10%, yellow 10–40%, blue 40–70%, green 70–100%. "
      "**b**, R2DT (left) and ViennaRNA (right) drawings of the folded structure, coloured by reactivity (SVG; strokes of the R2DT drawing thickened for print). "
      "**c**, The RDAT file line by line, with the first 90 of the 298 values of REACTIVITY and REACTIVITY_ERROR."],
     ["The files shown are those written by the release-28 run of 00063 (HEK293, DMS in vivo), unchanged. "
      "The transcript-coordinate tracks and base pairs were loaded into IGV 2.19.7, with the record's sequence as a one-sequence genome. "
      "The SVG drawings were rasterised with headless Chrome. "
      "7SL RNA was chosen because R2DT draws it and 81% of its A and C positions have a value."],
     ["For each transcript with a reactivity profile, the pipeline writes reactivity and Shannon entropy tracks, base pairs, structure drawings and an RDAT file (a–c), "
      "together with a MultiQC report for the dataset. "
      "Of 140 curated datasets, 80 have been run. A QC check stopped 37: 25 had no biological replicates, 11 had low replicate correlation and one had too little read depth. "
      "On these the pipeline stops and reports why, where standalone RNA Framework or ShapeMapper 2 would still write profiles. "
      "The other 43 completed, giving reactivity profiles for 1,190 transcripts (1,110 distinct) in 14 species."]),

    ("Supplementary Fig. S2 | New NAI and DMS folding defaults",
     [(os.path.join(TOP, "s2_fold_defaults", "fold_defaults.png"), 16.5)],
     ["**a**, The slope and intercept the pipeline used before version 2.0.0, taken from the papers that fitted them, and the data they were fitted on. "
      "**b**, Agreement (mFMI) between each reference structure and the whole transcript refolded by the pipeline, at the published (open circles) and new (diamonds) slope and intercept. "
      "Left, NAI (2.2 / −0.8 to 2.2 / −0.6); right, DMS (4.6 / −2 to 3.0 / −0.6). "
      "Each row is one dataset, averaged over its structures (number in brackets), and the numbers at right are the change. "
      "Only reference structures with rf-eval AUROC ≥ 0.7 are used, so that a structure the data disagree with does not drive the choice. "
      "Better and worse mean a change of more than 0.005."],
     ["**Reference structures.** Profiles in Supplementary Figs. S2–S4 were scored against the pipeline's quality-control reference structures. "
      "rRNA structures are from the Comparative RNA Web site (CRW); the others are Rfam consensus structures projected onto each record, excluding projections with under 30% of bases paired.",
      "**Published settings.** Marinus et al. fitted the NAI setting with rf-jackknife on in vivo SHAPE-MaP data from *E. coli*, scored against the CRW 16S and 23S rRNA structures. "
      "Borovská et al. fitted the DMS setting with rf-jackknife on DMS-MaPseq profiles of human total RNA, optimised on 28S rRNA alone.",
      "**New settings.** We used the reprocessed datasets that have rf-eval reference structures (those of Supplementary Fig. S4, and 00137, which has no published profile to compare with). "
      "We kept structures with ≥70% of probe-readable positions measured in every replicate, one copy per Rfam family, no U snRNAs or 7SK, and rf-eval AUROC ≥ 0.7. "
      "For each structure and condition, rf-jackknife (RNA Framework, with the pipeline's rf-fold settings and ViennaRNA 2.7.2) scored slopes 0 to 5 and intercepts −2.4 to +1.2 in steps of 0.2, folding the reference window. "
      "Candidate settings for a chemistry had to raise the mean mFMI over its datasets without making any dataset worse by more than 0.03. "
      "They were also chosen from all structures of the chemistry pooled, leaving out each dataset, and then each organism, in turn. "
      "Candidates were then checked as the pipeline uses them: each whole transcript was refolded with rf-fold and the fold was scored over the reference window. "
      "rf-jackknife 2.9.8 weights references unequally when given several at once and skips the upper end of each range (dincarnato/RNAFramework#101, fixed upstream). "
      "We therefore ran every structure on its own and extended the slope range to 5.2, so that 5.0 is tested."],
     ["Both published settings were fitted on the rRNA of one organism (a), whereas the NAI datasets here are all viruses and the DMS datasets come from six organisms. "
      "Tuning each dataset on some of its reference structures did not carry over to its other structures (4 of 15 datasets better, 7 worse, mean change in mFMI −0.009). "
      "The pipeline therefore does not tune per dataset. A single setting per chemistry did carry over. "
      "For NAI, the pooled best setting did not hold for an organism left out. "
      "A smaller change, to the intercept alone (2.2 / −0.6), gained little (mean mFMI 0.883 to 0.893 over 40 structures), but no dataset became worse by more than 0.016. "
      "For DMS, 3.0 / −0.6 was the best setting with all structures pooled. "
      "It held when each organism was left out of the choice (mean gain +0.045 on the organism left out, none worse). "
      "Refolding whole transcripts at this setting brought the fold closer to the reference in 9 of 11 DMS datasets and further from it in one (*E. coli*, 00085, −0.016). "
      "Mean mFMI rose from 0.779 to 0.829 over 52 structures. "
      "These have been the pipeline's defaults since version 2.0.0. Other chemistries keep their defaults, as no setting gained for them."]),

    ("Supplementary Fig. S3 | The pipeline is as accurate as standalone RNA Framework and ShapeMapper 2 on the same reads",
     [(os.path.join(TOP, "s3_accuracy", "accuracy.png"), 16.5)],
     ["**a**, ROC curves for *S. cerevisiae* 18S rRNA probed with DMS in vivo (00035), for the pipeline and the two standalone tools. "
      "**b**, AUROC of the pipeline against standalone RNA Framework (left) and against ShapeMapper 2 (right), computed for both tools over the positions both report (A and C for DMS). "
      "Each point is one structure under one condition, and marker shape gives the dataset. Dashed line, identity; Δ, pipeline minus the other tool."],
     ["For four datasets (00025, 00031, 00035, 00140) we ran standalone RNA Framework and ShapeMapper 2.3.2 on the pipeline's input reads, reference sequences and untreated controls. "
      "RNA Framework was run as rf-map -b2 -bs, rf-count -m and rf-norm -sm 3 -nm 3 (-rb AC for DMS). ShapeMapper was run with default settings (--dms for DMS). "
      "Compared with standalone RNA Framework, the pipeline also filters reads by median base quality. "
      "It reports a position only where every sample has at least 1,000 reads (the rf-norm default is 10), normalises over the whole experiment and, for DMS, normalises in 50-nt windows. "
      "Profiles were scored against the reference structures of Supplementary Fig. S2. "
      "Accuracy is the AUROC of the replicate-averaged reactivity for separating unpaired from paired positions. "
      "It is computed for both tools over the positions both report, requiring at least three unpaired and three paired positions, so that the two are compared on the same bases. "
      "00031, which fails the pipeline's QC gate, is not shown."],
     ["The pipeline's AUROC was within 0.02 of standalone RNA Framework for 11 of 17 structures and conditions, and ahead for 7 (median difference −0.001). "
      "By dataset, the median difference was −0.003 on *E. coli* rRNA (00140), −0.020 on the SARS-CoV-2 elements (00025) and +0.027 on yeast rRNA and tRNA (00035). "
      "Against ShapeMapper 2 the median difference over 14 structures was +0.001, with the pipeline ahead for 7. "
      "ShapeMapper discards reads with mapping quality below 10, so it reports only part of structures whose sequence is shared between records: "
      "16% of *E. coli* 16S and 34% of 23S rRNA, and 21% of the SARS-CoV-2 s2m element. "
      "The largest differences fall on these small shared sets of positions (+0.20 on s2m, over 10 positions)."]),

    ("Supplementary Fig. S4 | The pipeline reproduces published reactivity profiles",
     [(os.path.join(TOP, "s4_published", "agreement_ab.png"), 17.0), (os.path.join(TOP, "s4_published", "agreement_c.png"), 17.0)],
     ["**a**, Left, the 34 published datasets reprocessed, one row per study (20 studies), and how their profiles were produced. "
      "Dots show Spearman ρ between our and the published profile for each molecule or condition, and grey ticks show agreement between our own replicates. "
      "For 00040 there is one dot per RNA class and condition. "
      "Right, AUROC of our and the published profiles against reference structures (unpaired positions as positives; A and C for DMS) for 126 structures and conditions from 30 datasets; "
      "for 00040, each RNA class and condition contributes its best-covered structure. Dashed line, identity. "
      "In both, colour gives the organism group, open markers were published with RNA Framework and filled markers with another method. "
      "All readouts are mutational profiling (MaP) unless stated. "
      "**b**, Our (blue, up) and published (grey, down) reactivities along 300-nt stretches of *E. coli* 16S rRNA (00140, extracted RNA) and *S. cerevisiae* 18S rRNA (00035, in vivo). "
      "These are an rRNA near the top of the agreement range (whole-molecule ρ = 0.97; the highest for any rRNA is 0.975, 00085) and one from the rRNA dataset with the lowest agreement (ρ = 0.72), "
      "each centred on its window of median agreement. "
      "**c**, Human 5S rRNA (00040, in vivo) and 18S rRNA (00063), chosen because our profiles cover every probe-readable position in every replicate, and not for agreement. "
      "Each is drawn with R2DT and coloured by our and the published reactivities and by their difference; grey dots are positions without a value."],
     ["For each dataset we downloaded the authors' processed profiles from GEO or the article's supplementary data. "
      "We compared them with the pipeline's rf-norm reactivities from the same raw reads. "
      "Published coordinates were mapped onto our reference records by sequence, through a global alignment where the references differed. "
      "The mapping was checked by scanning offsets of ±5 nt and both orientations. "
      "DMS profiles were compared on A and C positions only, and acylation profiles on all positions. Replicates were averaged. "
      "Agreement is Spearman's ρ over positions with a value in both profiles. "
      "Accuracy is the AUROC, computed in the same way for both profiles, against the reference structures of Supplementary Fig. S2. "
      "Both profiles needed values at ≥70% of the structure's probe-readable positions (ours in every replicate), so that the two AUROCs rest on most of the structure. "
      "We kept one best-covered copy per Rfam family and left out U snRNAs and 7SK. "
      "Where the authors deposited raw mutation frequencies or counts (00014, 00100, 00119, 00139), only rank statistics are meaningful."],
     ["Median agreement over the 34 datasets was ρ = 0.87. Of the 33 datasets other than human small RNAs, 21 reached 0.85 and 28 reached 0.75. "
      "The lowest were SARS-CoV-2 variants probed in cells (00101–00104, ρ = 0.59–0.67), where our own replicates agree no better (0.57–0.60). "
      "Our and the published profiles were equally accurate against reference structures (a, right). "
      "Over 126 structures and conditions, AUROC differed by a median of 0.030 (Pearson r = 0.82), with ours ahead on 63, behind on 62 and tied on one. "
      "Differences above 0.05 went both ways (23 ahead, 20 behind). "
      "The agreement held for the 24 datasets published with methods independent of RNA Framework (median difference 0.036 over 107 structures), as well as for the 10 published with it (0.017 over 19). "
      "Keeping only structures where either profile reaches AUROC 0.7 gives the same result (89 points, median 0.030). "
      "For human small RNAs (00040), snoRNAs, rRNAs and snRNAs matched the published profiles (median ρ = 0.69–0.79) about as well as our replicates agreed. "
      "tRNAs matched less well (0.42 in vivo, 0.59 in vitro) and miRNAs did not match."]),
]


def add_runs(par, text):
    # split on **bold** and *italic* markers and add each piece as a run
    for piece in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*)", text):
        if piece.startswith("**"):
            par.add_run(piece[2:-2]).bold = True
        elif piece.startswith("*"):
            par.add_run(piece[1:-1]).italic = True
        elif piece:
            par.add_run(piece)


doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
sec.left_margin = sec.right_margin = Cm(2.0)
sec.top_margin = sec.bottom_margin = Cm(2.0)
normal = doc.styles["Normal"]
normal.font.name = "Arial"
normal.font.size = Pt(10)
normal.paragraph_format.space_after = Pt(6)
for name in ("Heading 1", "Heading 2"):
    st = doc.styles[name]
    st.font.name = "Arial"
    st.font.color.rgb = None
st1, st2 = doc.styles["Heading 1"], doc.styles["Heading 2"]
st1.font.size, st2.font.size = Pt(12), Pt(10.5)

for i, (title, images, legend, methods, results) in enumerate(FIGURES):
    h = doc.add_heading(title, level=1)
    h.paragraph_format.page_break_before = bool(i)
    for path, width in images:
        doc.add_picture(path, width=Cm(width))
    for t in legend:
        add_runs(doc.add_paragraph(), t)
    doc.add_heading("Methods", level=2)
    for t in methods:
        add_runs(doc.add_paragraph(), t)
    doc.add_heading("Results", level=2)
    for t in results:
        add_runs(doc.add_paragraph(), t)

out = os.path.join(HERE, "supplement.docx")
doc.save(out)
print(out)
