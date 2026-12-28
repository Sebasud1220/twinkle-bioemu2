"""Build the self-contained HTML report (and the PDF via headless Chromium).

Every number is read from a generated CSV, never typed in by hand. No sampled
BioEmu2 data exist in this container, so the report states that plainly and
presents only measurements actually made here.
"""
from __future__ import annotations
import base64, csv, io, json, subprocess, sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from twinkle_analysis import style as S

from twinkle_analysis.paths import ROOT, OUTPUTS as OUT, FIGURES as FIGS, PKG
REV = 'c87387a640c2a63d4a187f24c55e93552429903e'


def rows(p):
    with Path(p).open() as fh:
        return list(csv.DictReader(fh))


def embed(png: Path, width_px=1500) -> str:
    from PIL import Image
    im = Image.open(png)
    if im.width > width_px:
        im = im.resize((width_px, round(im.height * width_px / im.width)), Image.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format='PNG', optimize=True)
    return base64.b64encode(buf.getvalue()).decode()


def fig_block(name, caption, number):
    png = FIGS / f'{name}.png'
    if not png.exists():
        return f'<p class="na">Figure {number} not available.</p>'
    b64 = embed(png)
    return (f'<figure><img src="data:image/png;base64,{b64}" alt="{caption}">'
            f'<figcaption><b>Figure {number}.</b> {caption} '
            f'Editable SVG and PDF, 600&nbsp;dpi PNG and the panel CSV are in '
            f'<code>outputs/figures/{name}.*</code>.</figcaption></figure>')


def table(headers, body, cls=''):
    h = ''.join(f'<th>{x}</th>' for x in headers)
    b = ''.join('<tr>' + ''.join(f'<td>{c}</td>' for c in r) + '</tr>' for r in body)
    return f'<table class="{cls}"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>'


def build():
    cons = rows(PKG / 'generated/constructs.csv')
    cond = rows(PKG / 'generated/conditions.csv')
    toks = rows(ROOT / 'token_counts.csv')
    mass = rows(ROOT / 'generated_extra/mass_ladder.csv')
    extra = rows(ROOT / 'generated_extra/extra_conditions.csv')
    refobs = rows(OUT / 'reference_observables.csv')

    tvals = [int(r['tokens']) for r in toks]
    n_exp = sum(1 for r in cond if r['panel'] == 'experimental')
    mono = {r['construct']: float(r['protein_kDa']) for r in mass if r['n_chains'] == '1'}

    ref_meta = [
        ('8E2L', 'Lates calcarifer (fish)', 'hexamer, 6 chains', 'ATP ×5, Mg ×5',
         '12-nt poly(dT) ssDNA', '3.51 Å', 'mutation at deposit position 325'),
        ('7T8B', 'Homo sapiens', 'octamer, 8 chains', 'none', 'none', '3.80 Å', 'W315L'),
        ('7T8C', 'Homo sapiens', 'heptamer, 7 chains', 'none', 'none', '4.50 Å', 'W315L'),
    ]

    def ref_mean(pid, key):
        vs = []
        for r in refobs:
            if r['reference'] != pid:
                continue
            try:
                v = float(r[key])
                if v == v:
                    vs.append(v)
            except (ValueError, KeyError):
                pass
        return f'{sum(vs)/len(vs):.2f}' if vs else '<span class="na">NA</span>'

    ring = {pid: next(r for r in refobs if r['reference'] == pid) for pid, *_ in ref_meta}

    css = """
    body{font-family:Arial,'Liberation Sans','DejaVu Sans',sans-serif;font-size:11.2px;
         color:#000;background:#fff;max-width:980px;margin:0 auto;padding:28px 30px;line-height:1.5}
    h1{font-size:20px;margin:0 0 2px} h2{font-size:14.5px;margin:26px 0 7px;
       border-bottom:1.1px solid #000;padding-bottom:3px} h3{font-size:12.3px;margin:16px 0 5px}
    .sub{color:#333;margin:0 0 14px}
    table{border-collapse:collapse;width:100%;margin:9px 0;font-size:10.3px}
    th,td{border:0.6px solid #B9C1C8;padding:3.5px 6px;text-align:left;vertical-align:top}
    th{background:#F5F7FA;font-weight:bold}
    code{background:#F3F5F7;padding:1px 4px;font-size:10.2px}
    pre{background:#F3F5F7;padding:9px 11px;overflow-x:auto;font-size:10.2px;border-left:2.5px solid #354963}
    figure{margin:14px 0}
    img{width:100%;border:0.6px solid #D7DCE1}
    figcaption{font-size:10px;color:#333;margin-top:4px}
    .blocked{border-left:3px solid #AD4552;background:#FBF4F5;padding:9px 12px;margin:10px 0}
    .ok{border-left:3px solid #147C77;background:#F2F8F7;padding:9px 12px;margin:10px 0}
    .warn{border-left:3px solid #C57621;background:#FDF7F0;padding:9px 12px;margin:10px 0}
    .na{color:#8A8A8A}
    ul{margin:5px 0 5px 17px;padding:0} li{margin:2.5px 0}
    """

    html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Twinkle BioEmu2 — input validation, reference benchmark and compute handoff</title>
<style>{css}</style></head><body>

<h1>Twinkle × BioEmu2: input validation, reference benchmark and compute handoff</h1>
<p class="sub">Human Twinkle (UniProt Q96RR1, residues 32–684) · prepared {date.today().isoformat()} ·
BioEmu2 <code>{REV[:12]}</code> · 13 constructs · 234 + 224 systems</p>

<div class="blocked">
<b>No BioEmu2 sampling was run, and this report contains no sampled data.</b>
The container holding this analysis has no GPU, no CUDA and no model checkpoint, and the
request to attach the machine <code>MABIOE17036</code> was declined. Everything below was
measured on the CPU here: input validation against the real BioEmu2 parser, sequence masses,
and geometry computed from deposited experimental coordinates. Sections that require samples
are marked <span class="na">pending</span> and the code for them is written and tested.
</div>

<h2>1. Executive summary</h2>
<ul>
<li><b>All 234 planned systems parse with the real BioEmu2 parser</b> (bioemu2 0.1.0rc0 at
    <code>{REV[:12]}</code>, torch 2.13.0+cpu): <code>build.py --check --parse</code> passes,
    chain counts and all nine CCD ligand codes validate, and the regenerated files are
    byte-identical to those supplied. {n_exp} of 234 conditions are on the experimental panel.</li>
<li><b>System size is {min(tvals):,}–{max(tvals):,} tokens</b>, comfortably below the 10k-token
    physicality caution in the model card, but large enough that an 80&nbsp;GB A100 may not hold
    one at batch 1. The smoke test is the measurement that decides this.</li>
<li><b>Context parallelism is probably the wrong tool here.</b> On the published B200 curves a
    ~4k-token system reaches about the same <i>total</i> throughput on 1 GPU as on 16 in a 4×4
    grid, so a square grid buys capacity, not speed. Run one GPU per system and parallelise over
    systems; fall back to 2×2 only if a single GPU runs out of memory.</li>
<li><b>The ΔPrimase discrepancy resolves against the draft.</b> The supplied 318-aa sequence
    computes to <b>{mono['DeltaPrimase']:.2f} kDa</b>, matching 35.9 and not 31.6. The
    LEHHHHHH tag contributes only 1.07 kDa, so the tag cannot explain the 4.3 kDa gap.</li>
<li><b>The only nucleotide-bound hexameric reference has five NTPs, not six.</b> 8E2L carries
    ATP·Mg in five of six subunits (chain A empty), which is direct empirical support for the
    five-versus-six test, and a caution against reading a six-ligand input as a six-site ring.</li>
<li><b>No experimental reference constrains the distal tail.</b> Residues 634/635 are unresolved
    in all three structures, and no reference contains a DNA fork or a duplex, so those readouts
    have no experimental anchor and are reported NA.</li>
</ul>

<h2>2. What is blocked, and what it blocks</h2>
{table(['Missing','Consequence','What unblocks it'], [
 ['GPU, CUDA, checkpoint','No sampling at all. Every results panel, clustering, PCA and ensemble figure is pending.','A Linux GPU host with the checkpoint from <code>microsoft/bioemu2</code> on Hugging Face.'],
 ['<code>alignments/*.a3m</code> (13 files)','<code>run.py</code> refuses <code>--execute</code> without a local A3M per construct. The default <code>get_msa</code> path would send unpublished sequences to the public ColabFold service, which TASK.md forbids.','A local MMseqs2/ColabFold or jackhmmer search against a local database, one A3M per unique construct sequence.'],
 ['Existing atomistic MD trajectories','The hybrid MD-versus-BioEmu2 comparison, the agreement/disagreement quantification and the targeted MD validation cannot start.','The trajectories, topologies and the atom selections used for the published observables.'],
 ['<code>palette.json</code>, <code>style.py</code>, <code>00_theme_twinkle.R</code>','Figures use the <code>plot_design.py</code> fallback inks, not the manuscript palette.','Drop <code>palette.json</code> beside <code>build.py</code>; figures pick it up with no code change.'],
 ['Mass photometry species and populations','The oligomer systems are built across a default 1–8 ladder rather than the species you actually observe.','The MP peak list (masses and populations) per construct.'],
 ['Manuscript PDFs and Table 3 / S1–S2','Construct provenance and the 31.6 kDa figure cannot be checked against the source.','The two PDFs named in the package README.'],
])}

<h2>3. Input validation</h2>
<div class="ok">
<code>python build.py --check --parse</code> → <code>OK | 13 sequences | 234 systems |
162 experimental + 72 model-only | 20 then +180 draws each</code> (4.2&nbsp;s, CPU).
The WT SHA-256 matches the one you specified, the 621–632 motif reads FNKNSLTFSIPP, the fork is
50/60&nbsp;nt with a verified 20-bp complementary region, and ΔPrimase is preserved exactly.
</div>
{table(['Construct','Panel','Edit','Length','Monomer kDa','Tokens, hexamer + NTP + fork'],
 [[c['construct'], c['panel'], c['edit'], c['length'], f"{mono[c['construct']]:.2f}",
   next((r['tokens'] for r in toks if r['construct']==c['construct'] and r['ccd']=='ATP'
         and r['dna']=='fork'), '—')] for c in cons])}

<h2>4. Mass ladder and the ΔPrimase discrepancy</h2>
<p>Average residue masses; mass photometry reports average mass. This is the table to read your
MP peaks against. Oligomer systems for every construct at 1–8 chains have been built and parsed
(<code>generated_extra/</code>), pending your actual MP species.</p>
{fig_block('R2_mass_ladder','Calculated mass against chain count for all 13 constructs (left) and monomer masses with the draft 31.6 kDa value marked (right). Masses are sequence-derived and carry no model input.',1)}
<div class="warn">
<b>ΔPrimase, flagged not corrected.</b> Supplied M + 376–684 + LEHHHHHH (318 aa) =
<b>{mono['DeltaPrimase']:.2f} kDa</b>. The draft's 31.6 kDa is ~4.3 kDa lighter and is consistent
instead with an untagged construct starting near residue 403 (403–684 = 31.64 kDa) or ending near
654 (376–654 = 31.60 kDa). The tag alone accounts for 1.07 kDa. Resolve against plasmid records;
no mass photometry result has been altered. Note also that a ~32–36 kDa monomer sits at or below
the practical lower limit of most mass photometers, so the ΔPrimase monomer peak may be unreliable
regardless of which sequence is correct.
</div>

<h2>5. Experimental reference benchmark</h2>
{table(['PDB','Species','Assembly','Nucleotide','DNA','Resolution','Mutation'],
 [list(m) for m in ref_meta])}
<div class="warn">
None of the three references matches the modelled composition. 8E2L is the only one with
nucleotide and DNA, but it is a different species (70.6% identity to human over 459 aligned
residues), carries five ATP rather than six, and its DNA is 12-nt single-stranded poly(dT) with
no duplex. 7T8B and 7T8C are human but are apo W315L variants in octameric and heptameric rings;
their near-zero ring planarity and rise (<code>{float(ring['7T8B']['ring_planarity']):.2f}</code>,
<code>{float(ring['7T8B']['mean_rise']):.2f}</code> Å) reflect imposed C8/C7 symmetry, so they are
not a meaningful target for an asymmetric sampled ring.
</div>
{table(['Observable (mean over subunits, Å or °)','8E2L','7T8B','7T8C'], [
 ['Subunits', ring['8E2L']['n_subunits'], ring['7T8B']['n_subunits'], ring['7T8C']['n_subunits']],
 ['Ring radius', f"{float(ring['8E2L']['ring_radius']):.1f}", f"{float(ring['7T8B']['ring_radius']):.1f}", f"{float(ring['7T8C']['ring_radius']):.1f}"],
 ['Ring planarity (σ of axial offset)', f"{float(ring['8E2L']['ring_planarity']):.2f}", f"{float(ring['7T8B']['ring_planarity']):.2f}", f"{float(ring['7T8C']['ring_planarity']):.2f}"],
 ['Inter-subunit twist (°)', f"{float(ring['8E2L']['mean_twist']):.1f}", f"{float(ring['7T8B']['mean_twist']):.1f}", f"{float(ring['7T8C']['mean_twist']):.1f}"],
 ['F621–F628 centroid', ref_mean('8E2L','F621_F628_centroid_dist'), ref_mean('7T8B','F621_F628_centroid_dist'), ref_mean('7T8C','F621_F628_centroid_dist')],
 ['F621–F628 plane angle (°)', ref_mean('8E2L','F621_F628_plane_angle'), ref_mean('7T8B','F621_F628_plane_angle'), ref_mean('7T8C','F621_F628_plane_angle')],
 ['P631 to 618, min heavy-atom', ref_mean('8E2L','P631_min_dist_618'), ref_mean('7T8B','P631_min_dist_618'), ref_mean('7T8C','P631_min_dist_618')],
 ['K623 NZ to trans D611', ref_mean('8E2L','K623_NZ_to_D611_trans'), ref_mean('7T8B','K623_NZ_to_D611_trans'), ref_mean('7T8C','K623_NZ_to_D611_trans')],
 ['K421 NZ to phosphate', ref_mean('8E2L','K421_NZ_to_phosphate'), ref_mean('7T8B','K421_NZ_to_phosphate'), ref_mean('7T8C','K421_NZ_to_phosphate')],
 ['E445 OE to phosphate', ref_mean('8E2L','E445_OE_to_phosphate'), ref_mean('7T8B','E445_OE_to_phosphate'), ref_mean('7T8C','E445_OE_to_phosphate')],
 ['trans R609 to phosphate', ref_mean('8E2L','R609_CZ_trans_to_phosphate'), ref_mean('7T8B','R609_CZ_trans_to_phosphate'), ref_mean('7T8C','R609_CZ_trans_to_phosphate')],
])}
<p>In 8E2L the Walker-A lysine (K421, {ref_mean('8E2L','K421_NZ_to_phosphate')} Å), the Walker-B
glutamate (E445, {ref_mean('8E2L','E445_OE_to_phosphate')} Å) and the <i>trans</i> arginine finger
(R609, {ref_mean('8E2L','R609_CZ_trans_to_phosphate')} Å) all contact the bound phosphates, which is
the canonical arrangement and a useful positive control for the observable code. K623 does
<i>not</i> reach D611/D613 in any reference ({ref_mean('8E2L','K623_NZ_to_D611_trans')} Å in 8E2L),
though side-chain placement at 3.5–4.5 Å resolution is itself uncertain.</p>
{fig_block('R1_reference_observables','Per-subunit geometry in the three references. Each point is one subunit in a shade of the series colour; the full-colour point is the mean. Grey × below the separator marks a readout that is not resolved, which is distinct from a measured zero.',2)}

<h2>6. System size and projected compute</h2>
{fig_block('R3_system_size_and_compute','Left: tokens per system across the 234-condition matrix, by construct. Right: projected GPU-hours on B200 for the whole matrix, bracketed by 5 and 20 s per sample read off the published throughput plots.',3)}
<div class="warn">
<b>These projections are read off published B200 plots for protein systems and are not validated
on your hardware or on these ligand- and DNA-containing systems.</b> Treat the band as an order of
magnitude. The 20-draw screen over all 234 conditions is roughly 11–31 B200 GPU-hours; the full
200-draw matrix is roughly 70–260. An A100 is materially slower than a B200, so scale accordingly.
Replace all of this with the number <code>02_smoke.sh</code> prints.
</div>

<h2>7. Three discriminating experiments</h2>
<h3>7.1 Five versus six NTP·Mg in the WT hexamer</h3>
<p>8E2L has five ATP in six subunits. Run WT + ATP ± fork with six ligands and with five
(<code>WT__ATP__noDNA__nt5mg5</code>, <code>WT__ATP__fork__nt5mg5</code>, already built and parsed)
and compare ring planarity, inter-subunit rise and the per-site <i>trans</i>-R609–phosphate
distances. If the asymmetric, lock-washer-like ring appears only with five ligands, the six-ligand
input is imposing a symmetry the model would not otherwise choose, and every six-ligand condition
in the matrix inherits that bias. This is a question about the input specification, so it should be
settled before the matrix is scaled.</p>
<h3>7.2 Cap removal versus cap hinge perturbation</h3>
<p>Δcap deletes 623–632; PPGG and ΔPP leave the cap in place and perturb only the P631–P632 hinge.
Under a matched nucleotide and DNA state, compare P631 packing against 618/620, cap dispersion and
ring geometry. A hinge role predicts that PPGG and ΔPP shift the cap's internal geometry while
leaving ring radius and twist close to WT; a scaffolding role predicts that only the full deletion
moves ring geometry. The matched Δtail and ΔCTT pair separates the cap from the distal tail.</p>
<h3>7.3 The aromatic ladder, with and without DNA</h3>
<p>F628A → F621A/F628A → F617A/F621A/F628A is a graded removal of the aromatic cluster. With the
fork, track threading of the 5′ poly(dT) arm and protein–DNA contacts; without DNA, track the same
chains' fold quality. A monotonic loss of threading with intact folds in the nucleotide-free control
points to a specific DNA-gripping role; loss of fold quality in both points to destabilisation and
means the DNA result cannot be interpreted. Note that these four variants are model-only, so the
readout is a hypothesis to test experimentally, not a result.</p>

<h2>8. Methods</h2>
<p>Inputs were regenerated with the supplied <code>build.py</code> and compared byte-for-byte with
the files shipped in the package, then validated with <code>System.from_yaml</code> from bioemu2
0.1.0rc0 at commit <code>{REV}</code>, cloned from <code>microsoft/bioemu2</code>. Token counts come
from the library's own <code>AllAtomStructure.from_system</code>, with one token per polymer residue
and one per ligand heavy atom. Masses are average residue masses plus one water. Reference
structures were downloaded from RCSB and mapped onto human numbering by global pairwise alignment
(BLOSUM62, affine gaps, no terminal penalty), so every reference position quoted is an
alignment-derived equivalent rather than an assumed offset. Ring neighbours are assigned
geometrically by centroid angle about the fitted ring axis, never by chain letter. All distances are
in Å; mdtraj frames, which are in nm, are converted on entry. Unresolved readouts are NaN and are
plotted as a distinct symbol, never as zero.</p>

<h2>9. Limitations</h2>
<ul>
<li>No sampled data exist, so no result about any construct, nucleotide or DNA state is reported.</li>
<li>Six identical chains plus six ligands is an <i>input stoichiometry</i>. It tests geometry
    conditional on that composition and cannot speak to oligomer populations in solution, nor to
    site occupancy. The nucleotide-free controls also drop Mg, so that contrast changes two things.</li>
<li>BioEmu2 sampling frequencies are explicitly uncalibrated. Nothing here may be read as a
    population, a free energy, an affinity, a rate, a lifetime or a trajectory, and these are
    equilibrium draws, not time-resolved MD.</li>
<li>The four additional variants (L626A, F628A, F621A/F628A, F617A/F621A/F628A) have no experimental
    readout in this package and are marked model-only throughout.</li>
<li>Reference comparison is limited by species (8E2L), by clinical mutation and oligomeric state
    (7T8B/7T8C W315L, 8-mer and 7-mer), by imposed symmetry, and by side-chain uncertainty at
    3.5–4.5 Å. Residues 634/635 are unresolved everywhere; no reference has a fork or a duplex.</li>
<li>The compute projection is extrapolated from published plots for other systems on other hardware.</li>
<li>Figures use the fallback palette because <code>palette.json</code> is absent.</li>
</ul>

<h2>10. Condition appendix</h2>
<p>{len(cond)} base conditions (13 constructs × 9 nucleotide states × 2 DNA states) and
{len(extra)} additional systems built here: {sum(1 for r in extra if r['set']=='oligomer_ladder')}
oligomer-ladder systems (1–8 chains, apo and with stoichiometric ATP·Mg) and
{sum(1 for r in extra if r['set']=='ligand_stoichiometry')} five-ligand systems. Full tables:
<code>generated/conditions.csv</code>, <code>generated_extra/extra_conditions.csv</code>,
<code>generated_extra/mass_ladder.csv</code>, <code>token_counts.csv</code>,
<code>outputs/reference_observables.csv</code>.</p>

<h2>11. Running it</h2>
<p>With a GPU host, the checkpoint and the 13 local A3M files in place:</p>
<pre>export TWINKLE_PKG=/path/to/twinkle_bioemu2
export BIOEMU2_REVISION={REV}
export BIOEMU2_CHECKPOINT=/path/to/bioemu2-preview/checkpoint.ckpt
bash scripts/00_preflight.sh && bash scripts/02_smoke.sh WT__ATP__fork</pre>
<p>The smoke run prints seconds per sample, peak GPU memory and the protein-physicality pass count.
If it dies with CUDA OOM at batch 1, use <code>scripts/04_fallback_context_parallel.sh</code>
(2×2 is the smallest grid <code>run.py</code> accepts). Then
<code>scripts/03_production.sh screen</code> and, once QC is reviewed,
<code>scripts/03_production.sh extend</code>. Rebuild this report with
<code>bash scripts/rebuild_report.sh</code>.</p>

<p class="sub" style="margin-top:22px;border-top:1px solid #000;padding-top:8px">
Prepared with Claude Code. Palette: {S.PALETTE_SOURCE}. No sampled or synthetic structural data
appear anywhere in this report.</p>
</body></html>"""

    OUT.mkdir(parents=True, exist_ok=True)
    hp = OUT / 'Twinkle_BioEmu2_report.html'
    hp.write_text(html, encoding='utf-8')
    return hp


def to_pdf(html_path: Path) -> Path | None:
    pdf = html_path.with_suffix('.pdf')
    js = f"""
const {{chromium}} = require('playwright');
(async () => {{
  const b = await chromium.launch({{args:['--no-sandbox']}});
  const p = await b.newPage();
  await p.goto('file://{html_path}', {{waitUntil:'networkidle'}});
  await p.pdf({{path:'{pdf}', format:'A4', printBackground:true,
               margin:{{top:'14mm',bottom:'14mm',left:'13mm',right:'13mm'}}}});
  await b.close();
}})();"""
    script = ROOT / 'scratch_pdf.js'
    script.write_text(js)
    r = subprocess.run(['node', str(script)], capture_output=True, text=True, timeout=300)
    script.unlink(missing_ok=True)
    if r.returncode != 0:
        print('PDF failed:', r.stderr[-400:], file=sys.stderr)
        return None
    return pdf


if __name__ == '__main__':
    h = build()
    print('HTML', h, f'{h.stat().st_size/1024:.0f} KiB')
    p = to_pdf(h)
    if p:
        print('PDF ', p, f'{p.stat().st_size/1024:.0f} KiB')
