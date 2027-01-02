#!/usr/bin/env python3
"""Draw the nf-demorigin metro map (light + dark SVG). Usage: metro_map.py [outdir]"""
import math, sys
from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "."); OUT.mkdir(parents=True, exist_ok=True)
W, H = 1900, 1816
FONT = "Helvetica, Arial, 'Liberation Sans', sans-serif"
THEMES = {
 "light": dict(bg="#ffffff", zone="#f1f3f5", zstroke="#dde1e6", text="#1b1f24", sub="#57606a", ring="#1b1f24",
               station="#ffffff", paper="#ffffff", grey="#8a929b", band="#3d4651", out="#1b1f24", bandtext="#ffffff",
   reads="#1a9d5a", hist="#c77800", vcf="#2f6fdb", struct="#8e4ec6", origin="#0c97a8", demo="#d6336c", dated="#9a6b3f", rep="#3d4651"),
 "dark": dict(bg="#0d1117", zone="#161b22", zstroke="#30363d", text="#f0f3f6", sub="#a5afba", ring="#f0f3f6",
               station="#0d1117", paper="#21262d", grey="#8b949e", band="#c9d1d9", out="#c9d1d9", bandtext="#0d1117",
   reads="#35c67a", hist="#f0a030", vcf="#5b9bff", struct="#b98aee", origin="#2fc3d5", demo="#ff6b98", dated="#c99a6b", rep="#c9d1d9"),
}
LW = 9

class Map:
    def __init__(s, t): s.t = THEMES[t]; s.z, s.l, s.s, s.x = [], [], [], []
    def c(s, k): return s.t.get(k, k)
    def zone(s, x, y, w, h, title, tx=24):
        s.z.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="22" fill="{s.c("zone")}" stroke="{s.c("zstroke")}" stroke-width="2"/>')
        s.text(x+tx, y+36, title, 23, "text", "start", 700)
    def text(s, x, y, txt, size=16, col="text", anchor="middle", weight=400, halo=False):
        h = f' stroke="{s.c("zone")}" stroke-width="5" paint-order="stroke" stroke-linejoin="round"' if halo else ""
        s.x.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{s.c(col)}"{h}>{escape(txt)}</text>')
    def line(s, col, pts, r=26, w=LW, dash=None, arrow=False):
        d = f"M{pts[0][0]},{pts[0][1]}"
        for a, b, c in zip(pts, pts[1:], pts[2:]):
            la, lc = math.dist(a, b), math.dist(b, c); q = min(r, la/2, lc/2)
            p = [b[i]+(a[i]-b[i])*q/la for i in (0,1)]; n = [b[i]+(c[i]-b[i])*q/lc for i in (0,1)]
            d += f" L{p[0]:.1f},{p[1]:.1f} Q{b[0]},{b[1]} {n[0]:.1f},{n[1]:.1f}"
        d += f" L{pts[-1][0]},{pts[-1][1]}"
        da = f' stroke-dasharray="{dash}"' if dash else ""
        s.l.append(f'<path d="{d}" fill="none" stroke="{s.c(col)}" stroke-width="{w}" stroke-linecap="{"butt" if dash else "round"}"{da}/>')
        if arrow:
            (x0,y0),(x1,y1) = pts[-2:]; a = math.atan2(y1-y0, x1-x0); L=15
            p = [(x1+L*math.cos(a), y1+L*math.sin(a))]+[(x1+9*math.cos(a+q), y1+9*math.sin(a+q)) for q in (math.pi/2,-math.pi/2)]
            s.l.append(f'<polygon points="{" ".join(f"{u:.1f},{v:.1f}" for u,v in p)}" fill="{s.c(col)}"/>')
    def station(s, x, y0, name, prog, y1=None, opt=False, mqc=False, dy=0):
        """name: list of bold lines; prog: list of program lines. y0..y1 = rails crossed."""
        y1 = y0 if y1 is None else y1; R = 13
        da = ' stroke-dasharray="6 4"' if opt else ""
        s.s.append(f'<rect x="{x-R}" y="{y0-R}" width="{2*R}" height="{y1-y0+2*R}" rx="{R}" fill="{s.c("station")}" stroke="{s.c("ring")}" stroke-width="4"{da}/>')
        if mqc: s.badge(x+21, y0-21)
        y = y1+R+22+dy
        for n in name: s.text(x, y, n, 17, "text", weight=700, halo=True); y += 19
        for p in prog: s.text(x, y, p, 15, "sub", halo=True); y += 17
    def badge(s, x, y):
        s.s.append(f'<circle cx="{x}" cy="{y}" r="10" fill="{s.c("rep")}"/><text x="{x}" y="{y+4.6}" font-size="13" font-weight="700" text-anchor="middle" fill="{s.c("bandtext")}">M</text>')
    def file(s, x, y, ext, label=(), kind="in", k=1.0):
        """x,y = centre. Inputs: filled band; outputs: outlined band."""
        w, h, f = 50*k, 60*k, 15*k; X, Y = x-w/2, y-h/2
        s.s.append(f'<path d="M{X},{Y+4} q0,-4 4,-4 H{X+w-f} L{X+w},{Y+f} V{Y+h-4} q0,4 -4,4 H{X+4} q-4,0 -4,-4 Z" fill="{s.c("paper")}" stroke="{s.c("out")}" stroke-width="2.6"/>'
                   f'<path d="M{X+w-f},{Y} V{Y+f} H{X+w}" fill="none" stroke="{s.c("out")}" stroke-width="2.6"/>')
        fs = 15 if k == 1 else 13
        bw = max(w+10, len(ext)*fs*.62+12); bh = 22*k+ (0 if k==1 else 4)
        fill, tc = (s.c("band"), "bandtext") if kind == "in" else (s.c("paper"), "text")
        s.s.append(f'<rect x="{x-bw/2}" y="{y-bh/2+6*k}" width="{bw}" height="{bh}" rx="4" fill="{fill}" stroke="{s.c("out")}" stroke-width="2.2"/>')
        s.text(x, y+6*k+fs*.36, ext, fs, tc, weight=700)
        yy = y+h/2+19
        for i, l in enumerate(label): s.text(x, yy, l, 15, "text" if i == 0 else "sub", weight=700 if i == 0 else 400, halo=True); yy += 17
    def out(s, x, y, ext):           # small output document above a station
        s.l.append(f'<path d="M{x},{y-12} V{y-34}" stroke="{s.c("grey")}" stroke-width="2.5"/>')
        s.file(x, y-56, ext, kind="out", k=.72)
    def svg(s):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="{FONT}" role="img" aria-labelledby="t d">'
          '<title id="t">nf-demorigin metro map</title><desc id="d">Inputs, steps, programs and outputs of the nf-demorigin Nextflow pipeline: read mapping and variant calling, VCF quality control, several lines of analysis (structure, origin, haplotypes, demography, dated specimens) and reporting.</desc>'
          f'<rect width="{W}" height="{H}" fill="{s.c("bg")}"/>' + "\n".join(s.z+s.l+s.s+s.x) + '</svg>\n')

def draw(theme):
    m = Map(theme)
    m.text(34, 52, "nf-demorigin", 40, "text", "start", 700)
    m.text(296, 52, "demographic modelling with GADMA2 or DIYABC, and the geographic origin and spread of a species", 21, "sub", "start")

    # ---------------------------------------------------------------- 1. reads
    m.zone(30, 80, 1550, 470, "1  Variant calling from reads  (--input)")
    R, HI = 270, 370
    m.line("grey", [(90,170),(335,170),(400,R)], w=5)                          # reference
    m.line("hist", [(90,R),(128,R),(190,HI),(278,HI),(345,R+10),(960,R+10),(1035,HI),(1110,HI),(1180,R+10),(1220,R+10)])
    m.line("reads", [(90,R),(1480,R),(1545,R),(1545,578),(160,578),(160,705),(1712,705)], r=40)
    m.line("grey", [(90,480),(494,480),(494,R+10)], w=5)                         # BAM
    m.line("grey", [(1070,480),(1290,480),(1290,R)], w=5)                        # GVCF
    m.file(90,170,"fasta",["Reference"]); m.file(90,R+4,"fastq",["Reads","+ samplesheet"]); m.file(90,475,"bam",["Aligned reads"])
    m.station(245,170,["Index reference"],["samtools, bwa-mem2, GATK"])
    m.station(245,R,["Trim"],["fastp"],mqc=True)
    m.station(245,HI,["Trim + merge pairs"],["fastp"],mqc=True)
    m.station(400,R,["Map"],["bwa-mem2, samtools"],R+10)
    m.station(245,480,["Set read groups"],["samtools"])
    m.station(590,R,["Mark duplicates"],["GATK MarkDuplicates","dedup_merged.py"],R+10,mqc=True)
    m.station(745,R,["Alignment stats"],["samtools stats"],R+10,mqc=True)
    m.station(900,R,["Mapping +","damage QC"],["bam_qc.py","mapping_summary.py"],R+10); m.out(900,R,"tsv")
    m.station(1070,HI,["Mask read ends"],["mask_damage.py"])
    m.station(1220,R,["Call variants"],["GATK","HaplotypeCaller"],R+10); m.out(1220,R,"g.vcf")
    m.file(1070,480,"g.vcf",["Existing GVCFs"]); m.station(1220,480,["Check + index"],["GATK, bcftools"])
    m.station(1366,R,["Joint genotyping"],["GATK GenomicsDB","+ GenotypeGVCFs"])
    m.file(1490,R,"vcf",["Cohort VCF"],"out")

    # ---------------------------------------------------------------- 2. VCF QC
    m.zone(30, 606, 1840, 300, "2  Polarise alleles and VCF quality control", 160)
    V = 705
    m.line("vcf", [(90,V+10),(1712,V+10)])
    m.line("grey", [(90,824),(338,824),(338,V+10)], w=5)
    m.line("grey", [(498,V+15),(498,820),(972,820),(972,V+19)], w=5, dash="11 7")
    m.text(735, 846, "--skip_qc: VCF already filtered", 15, "sub")
    m.file(90,V+4,"vcf",["VCF + popmap"]); m.file(90,822,"fasta",["Outgroup","genomes / reads"])
    m.station(245,824,["Align outgroup"],["minimap2, samtools"],opt=True)
    m.station(422,V,["Ancestral alleles"],["bcftools"],V+10,opt=True)
    m.station(588,V,["Site + genotype filter"],["bcftools"],V+10)
    m.station(752,V,["Mixture check"],["genotype_qc.py"],V+10)
    m.station(895,V,["Sample QC"],["vcf_sample_qc.py"],V+10); m.out(895,V,"popmap")
    m.station(1050,V,["Final filter + thin"],["bcftools"],V+10)
    m.station(1205,V,["VCF stats"],["bcftools stats"],V+10,mqc=True)
    m.station(1345,V,["Callable sites"],["callable_sites.py"],dy=10); m.out(1345,V,"json")
    m.station(1490,V,["Genotype QC"],["genotype_qc.py"],V+10); m.out(1490,V,"tsv")
    m.station(1625,V,["Clonality"],["clonality.py"],V+10); m.out(1625,V,"tsv")

    # ---------------------------------------------------------------- 3. analyses
    m.zone(30, 966, 1370, 820, "3  Population models  (several lines of evidence)", 84)
    m.zone(1420, 966, 450, 820, "4  Report")
    m.text(1444, 1032, "QC tables from stages 1 and 2 also feed", 15, "sub", "start"); m.text(1444, 1051, "the report and the workbook.", 15, "sub", "start")
    RX = 1500; ry = dict(struct=1294, origin=1304, demo=1314, dated=1324)
    for i, k in enumerate(["struct","origin","demo","dated"]):
        o = V-10+i*10; xr = 1848-i*10; yb = 946-i*10; xl = 82-i*10
        head = [(1750,o),(xr,o),(xr,yb),(xl,yb)]
        if k == "struct": p = [(xl,1102),(1390,1102),(1440,ry[k]),(RX,ry[k])]
        if k == "origin": p = [(xl,1254),(1390,1254),(1430,ry[k]),(RX,ry[k])]
        if k == "demo":   p = [(xl,1264),(320,1264),(400,1432),(1350,1432),(1430,ry[k]),(RX,ry[k])]
        if k == "dated":  p = [(xl,1580),(1050,1580),(1140,1442),(1358,1442),(1440,ry[k]),(RX,ry[k])]
        m.line(k, head+p, r=30)
    # DIYABC: the demography line's optional branch
    m.line("demo", [(62,1264),(62,1726),(1384,1726),(1384,1420),(1452,1334),(RX,1334)], r=30, dash="14 8")
    m.file(1740,V+4,"vcf",["Analysis VCF","all SNPs,","LD-thinned"],"out")

    S = 1102
    m.station(245,S,["Introductions"],["introductions.py"]); m.out(245,S,"tsv")
    m.station(405,S,["f-statistics"],["structure_stats.py"]); m.out(405,S,"tsv")
    m.station(550,S,["Migration tree"],["TreeMix"]); m.out(550,S,"treeout")
    m.station(695,S,["Prepare K runs"],["PLINK, bcftools"])
    m.station(850,S,["Ancestry, K = 1..n"],["ADMIXTURE"]); m.out(850,S,"Q")
    m.station(1060,S,["Date each lineage"],["GADMA2 (source + lineage)"]); m.out(1060,S,"json")

    O = 1254
    m.line("grey", [(245,1164),(245,1225)], w=4, dash="9 6", arrow=True)
    m.station(245,O,["Refine populations"],["refine_populations.py"],O+10,opt=True)
    m.line("grey", [(540,1310),(592,1310),(625,O)], w=5)
    m.file(540,1306,"csv"); m.text(577,1338,"Coordinates",15,"text","start",700,True)
    m.station(750,O,["Expansion origin (\u03c8, TDOA)"],["demorigin_tools.py"]); m.out(750,O,"tsv")
    m.station(990,O,["Diversity cline"],["demorigin_tools.py"]); m.out(990,O,"tsv")
    m.station(1200,O,["Haplotype checks"],["haplotype_checks.py"]); m.out(1200,O,"tsv")

    D = 1432
    m.station(430,D,["Build SFS"],["demorigin_tools.py"]); m.out(430,D,"fs")
    m.station(546,D,["Tree check"],["tree_check.py"]); m.out(546,D,"tsv")
    m.station(645,D,["Fit models"],["GADMA2"])
    m.station(754,D,["Summarise fits"],["moments, demes"]); m.out(754,D,"yml")
    m.station(908,D,["Confidence intervals"],["Godambe, moments"]); m.out(908,D,"tsv")
    m.station(1060,D,["Refit fallback"],["moments"]); m.out(1060,D,"tsv")
    m.station(1225,D,["Museum-date bias"],["msprime, moments"],D+10); m.out(1225,D,"tsv")
    T = 1580
    m.line("grey", [(245,1480),(300,1480),(380,T)], w=5)
    m.file(245,1480,"csv",["Collection years"])
    m.station(585,T,["Old-specimen sensitivity"],["old_sample_sensitivity.py"]); m.out(585,T,"tsv")
    m.station(895,T,["Temporal signal"],["temporal_signal.py"]); m.out(895,T,"json")

    B = 1726
    m.text(84, B-22, "--demography diyabc", 15, "sub", "start")
    m.text(372, B-24, "order of branching and number of arrivals; with --diyabc_test_origin, also the origin", 15, "sub", "start")
    m.station(330,B,["Write histories"],["diyabc_prepare.py"],opt=True); m.out(330,B,"txt")
    m.station(560,B,["Simulate each history"],["DIYABC"],opt=True)
    m.station(790,B,["Vote on the claims"],["abcranger (random forest)"],opt=True)
    m.station(1040,B,["Fit check + verdict"],["diyabc_summary.py"],opt=True); m.out(1040,B,"tsv")

    # ---------------------------------------------------------------- 4. report
    m.line("rep", [(RX,1309),(1790,1309)])
    for x, ext, lab in ((1500,"html",["Science report","maps, figures"]),(1645,"xlsx",["Workbook","all statistics"]),(1790,"html",["MultiQC report"])):
        m.line("grey", [(x,1384),(x,1406)], w=4, arrow=True); m.file(x,1459,ext,lab,"out")
    m.station(1500,1294,["Report"],["make_report.py"],1334)
    m.station(1645,1309,["Export tables"],["export_results.py"],dy=15)
    m.station(1790,1309,["Read + VCF QC"],["MultiQC"],dy=15)

    # ---------------------------------------------------------------- legend
    m.zone(1600, 80, 270, 470, "Key")
    y = 142
    for k, l in (("reads","Reads"),("hist","Historical / damaged"),("vcf","Existing VCF"),("struct","Population structure"),
                 ("origin","Origin and founding"),("demo","Demography"),("dated","Dated specimens")):
        m.line(k, [(1624,y),(1664,y)]); m.text(1680,y+5,l,16,"text","start"); y += 31
    y += 8
    m.s.append(f'<circle cx="1644" cy="{y}" r="11" fill="{m.c("station")}" stroke="{m.c("ring")}" stroke-width="4"/>'); m.text(1680,y+5,"Step",16,"text","start"); y += 34
    m.s.append(f'<circle cx="1644" cy="{y}" r="11" fill="{m.c("station")}" stroke="{m.c("ring")}" stroke-width="4" stroke-dasharray="6 4"/>'); m.text(1680,y+5,"Step off by default",16,"text","start"); y += 34
    m.badge(1644,y); m.text(1680,y+5,"Feeds MultiQC",16,"text","start"); y += 40
    m.file(1632,y+2,"in",k=.72); m.file(1682,y+2,"out",kind="out",k=.72); m.text(1712,y+5,"Input, output file",16,"text","start")
    return m.svg()

for t in THEMES: (OUT/f"nf-demorigin_metro_map_{t}.svg").write_text(draw(t), encoding="utf-8")
