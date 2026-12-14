#!/usr/bin/env python3
"""Per-read Y'-COPY plot. Anchor ALWAYS on the left, telomere on the right (reads
flipped for consistency). Each Y' copy = one box colored by identity; the gaps
BETWEEN copies (ITS = inter-Y' telomere spacer) are shaded grey; anchor = dark
gray, telomere side = black. Right label = copy count + composition and, when the
features TSV carries v2 path columns, the inferred origin path
("gained from: chr13L[1-2]:ID2,ID1,ID2,ID1(circ x2.0 strong) > chr4R[1-2]:ID1,ID1").

Usage: plot_yprime_copies.py <features_dir> <base_name> <output_dir> [--only-gain] [--schematic]
                             [--reads <file with read_ids>] [--id-map <sample>_read_id_map.tsv]
                             [--tiers <sample>_onion_skin_events.tsv [--onion-only]]
                             [--day0-bed <label BED> --y-prime-lib <Y' library FASTA> [--y-prime-id-level family|variant]]
--day0-bed / --y-prime-lib (schematic): draw the end's day-0 structure on top as a reference row --
the day-0 Y' copies with their IDs (named as analyze_features.py names them) and ITS lengths, or no
Y' for an X-only end -- with a dotted guide where the day-0 array ends. Without them the plot has
no reference row. Either way, a red bar on each read marks the first copy that differs from day 0
(y_prime_divergence_idx); the copies left of it are the day-0 copies, kept.
--tiers: the onion-skin events table (onion_skin_summary.py --events-out). With it, the
schematic groups reads by onion-skin tier -- named repeats (the onion-skin calls) on top,
then unconfirmed repeats, then every other gain-like read -- each group under its own
header and divider, and the read's tier in its row label.
--onion-only (with --tiers): draw only the onion-skin and possible onion-skin reads; the
title gives how many other gain-like reads were left out. An end with none gets no figure,
and a figure left from an earlier run is removed.
Row labels carry the chr_end when the TSV has a chr_end column (so a combined file of reads
from several ends stays readable).
"""
import os, glob, re, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from itertools import groupby

feat_dir, base, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
only_gain = "--only-gain" in sys.argv[4:]
# --schematic: not to scale -- every Y' copy the same width, a fixed gap between copies with
# the measured ITS length (bp) printed above it; anchor and telomere side as fixed blocks.
schematic = "--schematic" in sys.argv[4:]
# --id-map <tsv>: translate pipeline read_ids (e.g. SRR33298449.63573) to the original
# ONT read names (UUIDs) in the row labels; TSV with columns read_id, original_name.
id_map = {}
if "--id-map" in sys.argv[4:]:
    with open(sys.argv[sys.argv.index("--id-map") + 1]) as fh:
        next(fh)
        for line in fh:
            a, b = line.rstrip("\n").split("\t")[:2]; id_map[a] = b
def show_id(rid):
    return id_map.get(rid, rid)
TIERS = [("named_repeat", "ONION SKIN: named repeat", "#B3261E"),
         ("unconfirmed_repeat", "Possible onion skin: unconfirmed repeat (ambiguous donor or weak circle)", "#9A5B00"),
         ("none", "Other gain-like reads (not onion skin)", "#444444")]
TIER_RANK = {t: i for i, (t, _, _) in enumerate(TIERS)}
TIER_TAG = {"named_repeat": "onion", "unconfirmed_repeat": "unconf", "none": "other"}
read_tier = None
onion_only = "--onion-only" in sys.argv[4:]
if onion_only and "--tiers" not in sys.argv[4:]:
    sys.exit("--onion-only needs --tiers <onion_skin_events.tsv>")
if "--tiers" in sys.argv[4:]:
    import csv
    read_tier = {}
    with open(sys.argv[sys.argv.index("--tiers") + 1]) as fh:
        for ev in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
            for rid in filter(None, (ev.get("read_ids") or "").split(",")):
                read_tier[rid] = ev.get("tier") or "none"
keep_ids = None
if "--reads" in sys.argv[4:]:
    keep_ids = {l.strip() for l in open(sys.argv[sys.argv.index("--reads") + 1]) if l.strip()}

def load_day0(bed, lib, level):
    """{chr_end: {'ids', 'its', 'pre', 'pre_to'}} -- the day-0 Y' array of every end in the label BED,
    with the IDs analyze_features.py compares reads against; pre = bp from the anchor to the first
    Y' (pre_to 'Y'') or, on an end without Y', to the telomere-side edge of the X (pre_to 'X end')."""
    import analyze_features as af
    from label_bed import read_label_bed
    af.Y_PRIME_ID_LEVEL = level
    tokens = af.build_reference_tokens(bed, af.build_y_prime_info(lib))
    rows = {r["name"]: r for r in read_label_bed(bed)}
    out = {}
    for name, a in rows.items():
        m = re.match(r"(chr\d+[LR])_anchor$", name)
        if not m: continue
        ce = m.group(1); left = ce.endswith("L")
        ys = [r for n, r in rows.items() if re.match(rf"{ce}_Y_Prime_\d+$", n)]
        xs = [r for n, r in rows.items() if n.startswith(f"{ce}_x_")]
        pre, pre_to = None, ""
        if ys:   # anchor -> first (anchor-proximal) Y'; L arms run toward coordinate 0
            pre, pre_to = (a["start"] - max(r["end"] for r in ys) if left else min(r["start"] for r in ys) - a["end"]), "Y'"
        elif xs:
            pre, pre_to = (a["start"] - min(r["start"] for r in xs) if left else max(r["end"] for r in xs) - a["end"]), "X end"
        toks = tokens.get(ce, [])
        out[ce] = dict(ids=[t[0] for t in toks], its=[t[1] for t in toks[:-1]], pre=pre, pre_to=pre_to)
    return out

day0 = None
if "--day0-bed" in sys.argv[4:]:
    if "--y-prime-lib" not in sys.argv[4:]:
        sys.exit("--day0-bed needs --y-prime-lib <Y' library FASTA>")
    level = sys.argv[sys.argv.index("--y-prime-id-level") + 1] if "--y-prime-id-level" in sys.argv[4:] else "family"
    day0 = load_day0(sys.argv[sys.argv.index("--day0-bed") + 1], sys.argv[sys.argv.index("--y-prime-lib") + 1], level)
os.makedirs(out_dir, exist_ok=True)
ITS_COLOR="#BDBDBD"; ANCHOR_COLOR="#555555"; TELO_COLOR="#111111"; BG="#F4F4F4"
DAY0_COLOR="#1B5E20"; DIV_COLOR="#D32F2F"
# Y' ID colours: the same scheme as the day-0 Y' map (draw_yprime_map.py) and every other Y'
# figure -- ID1 grey, ID2 red, ... -- taken from the day-0 Y' library's headers when given.
from yprime_colors import YPrimeColors, label_ink, id_sort_key
_lib = sys.argv[sys.argv.index("--y-prime-lib") + 1] if "--y-prime-lib" in sys.argv[4:] else None
_level = sys.argv[sys.argv.index("--y-prime-id-level") + 1] if "--y-prime-id-level" in sys.argv[4:] else "family"
_palette = YPrimeColors(_lib, variant=(_level == "variant")); _idc = set()   # IDs drawn in the current figure
def id_color(i):
    _idc.add(i)
    return _palette(i)
def parse_positions(s):
    out=[]
    for part in s.split(";"):
        if ":" not in part: continue
        idn,rng=part.rsplit(":",1)
        try: a,b=rng.split("-"); out.append((idn,int(a),int(b)))
        except: pass
    return out
def rle_str(ids):
    return ",".join(f"{k}×{c}" if (c:=len(list(g)))>1 else k for k,g in groupby(ids))

for f in sorted(glob.glob(f"{feat_dir}/{base}_chr*_features.tsv")):
    end=os.path.basename(f).replace(f"{base}_","").replace("_features.tsv","")
    lines=open(f).read().splitlines()
    if len(lines)<2: continue
    h=lines[0].split("\t"); idx={c:i for i,c in enumerate(h)}
    reads=[]; _idc.clear()      # legend: only the IDs in this figure
    for line in lines[1:]:
        p=line.split("\t")
        if len(p)<len(h): continue
        status=p[idx["y_prime_recombination_status"]]
        if only_gain and status!="Y' Gain": continue
        if keep_ids is not None and p[idx["read_id"]] not in keep_ids: continue
        copies=sorted(parse_positions(p[idx["y_prime_positions"]]), key=lambda x:x[1])
        if not copies: continue
        rlen=int(p[idx["read_length"]])
        astart=int(float(p[idx["anchor_start"]] or 0)); aend=int(float(p[idx["anchor_end"]] or 0))
        # flip so the anchor is on the LEFT (anchor internal, telomere distal on right)
        amid=(astart+aend)/2; ymid=(copies[0][1]+copies[-1][2])/2
        flip = amid > ymid
        tf = (lambda a,b: (rlen-b, rlen-a)) if flip else (lambda a,b: (a,b))
        astart,aend = tf(astart,aend)
        copies=sorted([(idn,)+tf(a,b) for idn,a,b in copies], key=lambda x:x[1])
        reads.append(dict(rid=p[idx["read_id"]], rlen=rlen, astart=astart, aend=aend,
                          status=status, copies=copies, ce=p[idx["chr_end"]] if "chr_end" in idx else end,
                          path=p[idx["y_prime_path"]] if "y_prime_path" in idx else "",
                          div=int(float(p[idx["y_prime_divergence_idx"]] or -1)) if "y_prime_divergence_idx" in idx else -1,
                          tier=(read_tier or {}).get(p[idx["read_id"]], "none")))
    n_other = 0
    if onion_only:
        n_other = sum(1 for r in reads if r["tier"] not in ("named_repeat", "unconfirmed_repeat"))
        reads = [r for r in reads if r["tier"] in ("named_repeat", "unconfirmed_repeat")]
        if not reads:
            stale = f"{out_dir}/{base}_{end}_ycopies_schematic.png"
            if os.path.exists(stale): os.remove(stale)
            continue
    if not reads: continue
    if read_tier is not None:
        reads.sort(key=lambda r:(TIER_RANK.get(r["tier"], 2), r["ce"], -len(r["copies"]), r["status"]))
    else:
        reads.sort(key=lambda r:(r["ce"], r["status"], -len(r["copies"])))
    n=len(reads); maxlen=max(r["rlen"] for r in reads)
    if schematic:
        BW, GAP, AW, TW, PRE = 1.0, 0.55, 0.9, 0.7, 0.8      # box, gap, anchor, telomere, anchor->first-copy widths
        # the day-0 reference row needs a single end (a combined file of several ends gets none)
        ref = day0.get(reads[0]["ce"]) if day0 and len({r["ce"] for r in reads}) == 1 else None
        maxcop=max([len(r["copies"]) for r in reads] + [len(ref["ids"]) if ref else 0])
        maxx=AW+PRE+maxcop*(BW+GAP)+TW
        def copy_x(j): return AW+PRE+j*(BW+GAP)                # left edge of copy j
        def div_x(d, n):                                       # boundary before copy d of an n-copy row
            return AW+PRE-0.1 if d==0 else (copy_x(n-1)+BW+0.12 if d>=n else copy_x(d)-GAP/2)
        # row positions, top to bottom; the day-0 row first, then with --tiers each tier group opens with a header row
        HEAD=1.5
        ys=[]; heads=[]; cur=0.0; prev=None
        if ref is not None:
            heads.append((cur, "day0")); cur+=HEAD; ref_y=cur; cur+=1.4
        for r in reads:
            if read_tier is not None and r["tier"]!=prev:
                heads.append((cur, r["tier"])); cur+=HEAD; prev=r["tier"]
            ys.append(cur); cur+=1.0
        span=cur
        fig,ax=plt.subplots(figsize=(max(9, 0.9*maxx+7), max(2.5, min(30, 0.55*span+1.5))))
        tier_n={t: sum(1 for r in reads if r["tier"]==t) for t,_,_ in TIERS}
        for k,(hc,t) in enumerate(heads):
            yh=span-1-hc-0.25
            if t=="day0":
                ax.text(-0.1, yh, f"DAY 0: expected structure of {reads[0]['ce']} (day-0 labels)",
                        va="center", ha="left", fontsize=9, fontweight="bold", color=DAY0_COLOR)
                continue
            _, htext, hcol = next(x for x in TIERS if x[0]==t)
            if k: ax.plot([-0.2, maxx+11], [yh+0.55, yh+0.55], color=hcol, lw=1.4, clip_on=False)
            ax.text(-0.1, yh, f"{htext}  ({tier_n[t]} read{'s' if tier_n[t]!=1 else ''})",
                    va="center", ha="left", fontsize=9, fontweight="bold", color=hcol)
        yt=[]; ytl=[]; ytc=[]
        if ref is not None:
            y=span-1-ref_y; x=0.0; n0=len(ref["ids"])
            ax.barh(y, AW, left=x, height=0.62, color=ANCHOR_COLOR, edgecolor="none"); x+=AW
            ax.plot([x, x+PRE], [y, y], color="#777777", lw=1.0, ls=(0,(2,2)))
            if ref["pre"] is not None:
                ax.text(x+PRE/2, y+0.36, f"{ref['pre']:,}", ha="center", va="bottom", fontsize=5.5, color="#555555")
            x+=PRE
            for j,idn in enumerate(ref["ids"]):
                ax.barh(y, BW, left=x, height=0.62, color=id_color(idn), edgecolor=DAY0_COLOR, linewidth=1.2)
                ax.text(x+BW/2, y, idn, ha="center", va="center", fontsize=6, color=label_ink(id_color(idn)), fontweight="bold"); x+=BW
                if j < n0-1:
                    ax.barh(y, GAP, left=x, height=0.62, color=ITS_COLOR, edgecolor="none")
                    if ref["its"][j] is not None:
                        ax.text(x+GAP/2, y+0.36, str(ref["its"][j]), ha="center", va="bottom", fontsize=6, color="#333333")
                    x+=GAP
            if n0: ax.plot([x, x+0.25], [y, y], color="#777777", lw=1.0, ls=(0,(2,2))); x+=0.25
            ax.barh(y, TW, left=x, height=0.62, color=TELO_COLOR, edgecolor="none"); x+=TW
            pre_txt = f"; {ref['pre']:,} bp anchor → {ref['pre_to']}" if ref["pre"] is not None else ""
            ax.text(x+0.15, y+0.16, f"day 0: {n0}× ({rle_str(ref['ids'])})" if n0 else "day 0: no Y' (X-only end)",
                    va="center", fontsize=6.5, fontweight="bold", color=DAY0_COLOR)
            ax.text(x+0.15, y-0.2, ("every read copy left of the red bar matches this array" if n0 else
                                    "every Y' copy on these reads was gained") + pre_txt,
                    va="center", fontsize=6.5, color=DAY0_COLOR)
            # dotted guide down through the reads where the day-0 array ends
            gx=div_x(n0, n0) if n0 else AW+PRE-0.1
            ax.plot([gx, gx], [-0.6, y-0.45], color=DAY0_COLOR, lw=0.9, ls=(0,(1,2)), alpha=0.7, zorder=0)
            yt.append(y); ytl.append(f"day 0 | {reads[0]['ce']} (expected)"); ytc.append(DAY0_COLOR)
        for i,r in enumerate(reads):
            y=span-1-ys[i]; x=0.0
            ax.barh(y, AW, left=x, height=0.62, color=ANCHOR_COLOR, edgecolor="none"); x+=AW
            first=r["copies"][0]; pre_bp=first[1]-r["aend"] if r["aend"]>0 else first[1]
            ax.plot([x, x+PRE], [y, y], color="#777777", lw=1.0, ls=(0,(2,2)))
            ax.text(x+PRE/2, y+0.36, f"{pre_bp:,}", ha="center", va="bottom", fontsize=5.5, color="#555555"); x+=PRE
            for j,(idn,a,b) in enumerate(r["copies"]):
                ax.barh(y, BW, left=x, height=0.62, color=id_color(idn), edgecolor="black", linewidth=0.5)
                ax.text(x+BW/2, y, idn, ha="center", va="center", fontsize=6, color=label_ink(id_color(idn)), fontweight="bold"); x+=BW
                if j < len(r["copies"])-1:
                    its=r["copies"][j+1][1]-b-1   # 1-based inclusive hit coordinates
                    ax.barh(y, GAP, left=x, height=0.62, color=ITS_COLOR, edgecolor="none")
                    ax.text(x+GAP/2, y+0.36, str(its), ha="center", va="bottom", fontsize=6, color="#333333"); x+=GAP
            if 0 <= r["div"] <= len(r["copies"]):                 # where the read departs from day 0
                dx=div_x(r["div"], len(r["copies"]))
                ax.plot([dx, dx], [y-0.42, y+0.31], color=DIV_COLOR, lw=2.4, solid_capstyle="butt", zorder=5)
            tail=r["rlen"]-r["copies"][-1][2]
            ax.plot([x, x+0.25], [y, y], color="#777777", lw=1.0, ls=(0,(2,2))); x+=0.25
            ax.barh(y, TW, left=x, height=0.62, color=TELO_COLOR, edgecolor="none")
            ax.text(x+TW/2, y+0.36, f"{tail:,}", ha="center", va="bottom", fontsize=5.5, color="#555555"); x+=TW
            ncop=len(r["copies"]); ids=[c[0] for c in r["copies"]]
            ax.text(x+0.15, y+0.16, f"{ncop}× ({rle_str(ids)})", va="center", fontsize=6.5, fontweight="bold")
            if r["path"]:
                path=r["path"] if len(r["path"])<=150 else r["path"][:147]+"..."
                ax.text(x+0.15, y-0.2, f"gained from: {path}", va="center", fontsize=6.5, fontweight="bold", color="#222222")
            tag = f'{TIER_TAG.get(r["tier"], "other")} | ' if read_tier is not None else ""
            yt.append(y); ytl.append(f'{tag}{r["ce"]} {show_id(r["rid"]) if id_map else r["rid"][-8:]} [{r["status"][:8]}]')
            ytc.append(next((c for t,_,c in TIERS if t==r["tier"]), "#444444") if read_tier is not None else "#000000")
        ax.set_yticks(yt); ax.set_yticklabels(ytl, fontsize=6)
        for lab,c in zip(ax.get_yticklabels(), ytc):
            lab.set_color(c)
            if c in ("#B3261E", DAY0_COLOR): lab.set_fontweight("bold")
        ax.set_ylim(-0.7, span-0.3); ax.set_xlim(-0.2, maxx+12); ax.set_xticks([])
        for sp in ("top","right","bottom"): ax.spines[sp].set_visible(False)
        ax.set_xlabel("schematic (not to scale): anchor → Y' copies (numbers above gaps = ITS length in bp; first number = bp from anchor to first copy; last = bp to read end) → telomere side")
        if onion_only:
            split = (f"{tier_n['named_repeat']} onion skin (named repeat), {tier_n['unconfirmed_repeat']} unconfirmed; "
                     f"{n_other} other gain-like read(s) not shown\n")
        else:
            split = (f"{tier_n['named_repeat']} onion skin (named repeat), {tier_n['unconfirmed_repeat']} unconfirmed, "
                     f"{tier_n['none']} other\n") if read_tier is not None else ""
        ax.set_title(f"{base}: {end} — {n} {'onion-skin' if onion_only else 'gain-like'} read(s)" + (": " + split if split else "\n") +
                     f"each Y' copy = one box (by identity); grey gap = ITS with its measured length; "
                     f"red bar = where the read first differs from day 0; "
                     f"right label: copy count (composition) and the inferred origin path")
        handles=[mpatches.Patch(color=ANCHOR_COLOR,label="anchor"), mpatches.Patch(color=ITS_COLOR,label="ITS (inter-Y' spacer)"),
                 mpatches.Patch(color=TELO_COLOR,label="telomere side"),
                 Line2D([], [], color=DIV_COLOR, lw=2.4, label="first copy that differs from day 0")]
        if ref is not None:
            handles.append(Line2D([], [], color=DAY0_COLOR, lw=0.9, ls=(0,(1,2)), label="end of the day-0 Y' array"))
        handles+=[mpatches.Patch(color=id_color(i),label=i) for i in sorted(_idc, key=id_sort_key)]
        ax.legend(handles=handles, fontsize=7, loc="lower right", frameon=False)
        fig.tight_layout()
        op=f"{out_dir}/{base}_{end}_ycopies_schematic.png"
        fig.savefig(op, dpi=130, bbox_inches="tight"); plt.close(fig)
        print(f"  {end}: {n} reads -> {os.path.basename(op)}")
        continue
    fig,ax=plt.subplots(figsize=(13, max(2.5, min(20, 0.32*n+1.5))))
    yt=[]; ytl=[]
    for i,r in enumerate(reads):
        y=n-1-i
        ax.barh(y, r["rlen"], left=0, height=0.72, color=BG, edgecolor="none")           # read
        for j in range(len(r["copies"])-1):                                              # ITS gaps
            g0=r["copies"][j][2]; g1=r["copies"][j+1][1]
            if g1>g0: ax.barh(y, g1-g0, left=g0, height=0.72, color=ITS_COLOR, edgecolor="none")
        if r["aend"]>r["astart"]:                                                        # anchor (left)
            ax.barh(y, r["aend"]-r["astart"], left=r["astart"], height=0.72, color=ANCHOR_COLOR, edgecolor="none")
        last=r["copies"][-1][2]
        if r["rlen"]>last:                                                               # telomere side (right)
            ax.barh(y, r["rlen"]-last, left=last, height=0.72, color=TELO_COLOR, edgecolor="none")
        for idn,a,b in r["copies"]:                                                      # each Y' copy
            ax.barh(y, b-a, left=a, height=0.72, color=id_color(idn), edgecolor="black", linewidth=0.5)
        ncop=len(r["copies"]); ids=[c[0] for c in r["copies"]]
        label=f"{ncop}× ({rle_str(ids)})"
        if r["path"]: label+=f"   gained from: {r['path']}"
        ax.text(r["rlen"]*1.005, y, label, va="center", fontsize=6)
        yt.append(y); ytl.append(f'{r["ce"]} {show_id(r["rid"]) if id_map else r["rid"][-8:]} [{r["status"][:8]}]')
    ax.set_yticks(yt); ax.set_yticklabels(ytl, fontsize=6)
    ax.set_ylim(-0.5, n-0.5); ax.set_xlim(0, maxlen*(1.85 if any(r["path"] for r in reads) else 1.30))
    ax.set_xlabel("Position on read (bp)     ← anchor (centromere-proximal)          (telomere-distal) →")
    ax.set_title(f"{base}: {end} — {n} read(s); each Y' copy = one box (by identity); grey = ITS spacer\n"
                 f"right label: copy count (composition) and the inferred origin path: donor[copies]:ids(circ x repeats support) > next donor")
    ax.grid(axis="x", linestyle=":", alpha=0.3)
    handles=[mpatches.Patch(color=ANCHOR_COLOR,label="anchor"),
             mpatches.Patch(color=ITS_COLOR,label="ITS (inter-Y' spacer)"),
             mpatches.Patch(color=TELO_COLOR,label="telomere side")]
    handles+=[mpatches.Patch(color=id_color(i),label=i) for i in sorted(_idc, key=id_sort_key)]
    ax.legend(handles=handles, fontsize=7, loc="center left", bbox_to_anchor=(1.0,0.5))
    fig.tight_layout()
    op=f"{out_dir}/{base}_{end}_ycopies.png"
    fig.savefig(op, dpi=130, bbox_inches="tight"); plt.close(fig)
    print(f"  {end}: {n} reads -> {os.path.basename(op)}")
