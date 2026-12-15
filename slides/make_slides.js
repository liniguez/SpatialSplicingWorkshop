const pptxgen = require("pptxgenjs");
// apply_theme.js comes from the pptx skill used to build the deck.
const { applyTheme } = require(process.env.APPLY_THEME || "./apply_theme.js");

const THEME = { name: "Workshop", headFontFace: "Calibri", bodyFontFace: "Calibri",
  colors: { dk1: "222222", lt1: "FFFFFF", dk2: "007BC3", lt2: "F3F4F6",
    accent1: "007BC3", accent2: "C70E7B", accent3: "FC6882", accent4: "54BCD1",
    accent5: "EF7C12", accent6: "6B7280", hlink: "007BC3", folHlink: "C70E7B" } };

const pres = new pptxgen();
pres.layout = "LAYOUT_16x9";           // 10 x 5.625 in
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Spatial splicing with long reads";
const C = pres.SchemeColor;

const titlePh = { name: "title", type: "title", x: 0.5, y: 0.35, w: 9, h: 0.75,
  fontSize: 30, bold: true, color: C.text1, valign: "middle", margin: 0 };
const num = { x: 9.0, y: 5.2, w: 0.6, h: 0.3, fontSize: 10, color: C.accent6, align: "right" };

pres.defineSlideMaster({ title: "TITLE", background: { color: C.background1 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 1.6, w: 8.4, h: 1.3,
      fontSize: 36, bold: true, color: C.text1, align: "center", valign: "bottom" }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 3.0, w: 8.4, h: 1.4,
      fontSize: 16, color: C.accent6, align: "center", valign: "top" }, text: "" } } ] });

pres.defineSlideMaster({ title: "TEXT_FIGURE", background: { color: C.background1 },
  slideNumber: num,
  objects: [
    { placeholder: { options: titlePh, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.5, y: 1.3, w: 4.4, h: 3.8,
      fontSize: 16, color: C.text1, valign: "top" }, text: "" } } ] });

pres.defineSlideMaster({ title: "TEXT_ONLY", background: { color: C.background1 },
  slideNumber: num,
  objects: [
    { placeholder: { options: titlePh, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.5, y: 1.3, w: 9, h: 3.8,
      fontSize: 16, color: C.text1, valign: "top" }, text: "" } } ] });

function bullets(items) {
  return items.map((t, i) => {
    const sub = t.startsWith("- ");
    return { text: sub ? t.slice(2) : t, options: { bullet: sub ? { indent: 15 } : true,
      indentLevel: sub ? 1 : 0, fontSize: sub ? 14 : 16, paraSpaceAfter: 6,
      breakLine: i < items.length - 1 } };
  });
}
function figBox(slide, label, x = 5.2, y = 1.3, w = 4.3, h = 3.8) {
  slide.addText("Figure: " + label, { x, y, w, h, isTextBox: true, objectName: "Figure placeholder",
    shape: pres.shapes.RECTANGLE, fill: { color: C.background2 },
    line: { color: C.accent6, width: 1, dashType: "dash" },
    fontSize: 12, italic: true, color: C.accent6, align: "center", valign: "middle" });
}
function content(title, items, fig, notes) {
  const s = pres.addSlide({ masterName: fig ? "TEXT_FIGURE" : "TEXT_ONLY" });
  s.addText(title, { placeholder: "title" });
  s.addText(bullets(items), { placeholder: "body" });
  if (fig) figBox(s, fig);
  if (notes) s.addNotes(notes);
  return s;
}

// 1. Title
let s = pres.addSlide({ masterName: "TITLE" });
s.addText("Alternative splicing in space with long reads", { placeholder: "title" });
s.addText("Authors · Affiliation\nConference · Date\nliniguez.github.io/SpatialSplicingWorkshop", { placeholder: "body" });

// 2. Roadmap
s = pres.addSlide({ masterName: "TEXT_ONLY" });
s.addText("Roadmap", { placeholder: "title" });
const steps = ["Splicing in bulk", "Single cell", "Long reads + 10x/Visium", "LiteraC", "Olfactory bulb"];
const cols = [C.accent1, C.accent2, C.accent3, C.accent4, C.accent5];
steps.forEach((t, i) => {
  const x = 0.5 + i * 1.84;
  s.addText(String(i + 1), { x: x + 0.55, y: 2.0, w: 0.6, h: 0.6, shape: pres.shapes.OVAL, isTextBox: true,
    fill: { color: cols[i] }, color: C.background1, bold: true, fontSize: 18, align: "center", valign: "middle", margin: 0 });
  s.addText(t, { x: x, y: 2.75, w: 1.7, h: 0.8, isTextBox: true, fontSize: 14, color: C.text1, align: "center", valign: "top" });
});
s.addNotes("About 13 minutes in total. Then the hands-on part of the workshop.");

// 3-12
content("Splicing quantification in bulk", [
  "Short-read RNA-seq is the standard",
  "Event-based: exon skipping, alternative 5'/3' sites, intron retention",
  "- Percent spliced in (PSI) from junction reads",
  "- e.g. rMATS, vast-tools, MAJIQ, LeafCutter",
  "Isoform-based: transcript abundance",
  "- e.g. Salmon, kallisto, RSEM"],
  "inclusion / exclusion reads and PSI = inclusion / (inclusion + exclusion)",
  "State of the art in bulk. Two families: events (PSI) and isoforms (abundance).");

content("The limits of bulk", [
  "One PSI per sample: an average of all the cells",
  "- A change in cell composition looks like a change in splicing",
  "Short reads see one or two junctions",
  "- Full isoforms must be inferred: ambiguous for multi-exon genes",
  "A reliable PSI needs many junction reads",
  "No spatial context"],
  "tissue → mixture of cells → a single PSI",
  "");

content("Single cell: resolution, but…", [
  "Droplet methods (10x Chromium): thousands of cells",
  "3' or 5' tag libraries",
  "- Reads pile up at one end: most internal exons are never seen",
  "Few reads per cell: very sparse",
  "- Deep sequencing or pooling cells is needed for a PSI",
  "Full-length methods (e.g. Smart-seq) cover the transcript, but far fewer cells"],
  "read coverage along a gene: 3' tag vs full-length",
  "");

content("Spatial transcriptomics", [
  "Visium: spots with spatial barcodes on a slide",
  "- Expression per spot + the tissue image",
  "Same chemistry as 10x",
  "- Same 3' bias for short reads",
  "Spots are not single cells: a few cells per spot"],
  "Visium slide / spot grid over the tissue",
  "");

content("Long reads: whole transcripts", [
  "Oxford Nanopore (and PacBio) read the full cDNA molecule",
  "- Every exon of the isoform in one read",
  "- No isoform inference needed",
  "Trade-offs",
  "- Fewer reads than Illumina",
  "- Higher error rate: harder barcode and UMI calling"],
  "short reads vs long reads over the same gene",
  "");

content("Coupling 10x / Visium with ONT", [
  "The full-length cDNA from 10x/Visium is split before fragmentation",
  "- One part to Illumina, one part to ONT",
  "Spot barcode and UMI are found in each long read",
  "- Each isoform gets its spot",
  "Lebrigand et al. 2023, Nucleic Acids Res 51(8):e47"],
  "Visium cDNA → Illumina + ONT → barcode/UMI → isoforms per spot",
  "");

content("LiteraC", [
  "Snakemake pipeline for long reads with cell or spatial barcodes",
  "- Read QC and filtering",
  "- Barcode / UMI assignment",
  "- Alignment",
  "- Gene and exon counts",
  "- Splicing counts: inclusion / exclusion per exon and spot",
  "QC: read funnel, lengths, saturation, transcript coverage"],
  "LiteraC workflow",
  "");

content("The mouse olfactory bulb", [
  "A layered structure, from the inside out:",
  "- Granule cell layer (GCL + RMS)",
  "- Mitral cell layer (MCL)",
  "- External plexiform layer (EPL)",
  "- Glomerular layer (GL)",
  "- Olfactory nerve layer (ONL)",
  "Different cell types per layer: a model to see splicing change in space"],
  "H&E image with the layers",
  "");

s = pres.addSlide({ masterName: "TEXT_ONLY" });
s.addText("Today's hands-on", { placeholder: "title" });
const today = ["QC", "Spatial\nExperiment", "Layers", "PSI per spot & layer", "Layer-specific exons", "Microexons", "ALRA"];
today.forEach((t, i) => {
  const x = 0.5 + i * 1.3;
  s.addText(t, { x, y: 2.1, w: 1.15, h: 1.0, shape: pres.shapes.ROUNDED_RECTANGLE, rectRadius: 0.1, isTextBox: true,
    fill: { color: C.background2 }, line: { color: C.accent6, width: 0.75 },
    fontSize: 12, color: C.text1, align: "center", valign: "middle", margin: 3 });
});
s.addText("liniguez.github.io/SpatialSplicingWorkshop", { x: 0.5, y: 3.6, w: 9, h: 0.5, isTextBox: true,
  fontSize: 16, color: C.accent1, align: "center",
  hyperlink: { url: "https://liniguez.github.io/SpatialSplicingWorkshop/" } });

content("Acknowledgements & references", [
  "Acknowledgements",
  "References",
  "- Lebrigand K. et al. (2023) Nucleic Acids Res 51(8):e47"], null, "");

(async () => {
  const f = "SpatialSplicingWorkshop_slides.pptx";
  await pres.writeFile({ fileName: f });
  await applyTheme(f, THEME);
  console.log("written");
})();
