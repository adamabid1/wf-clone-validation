#!/usr/bin/env python3
import argparse
import os
import re
import statistics
from pathlib import Path

RX = re.compile(r'_(?P<tig>[A-Z]_tig\d+?)_(?P<bp>\d+)_bp_(?P<depth>[0-9.]+)x$') # pattern to match contig names

def parse_phylip(phylip: Path): # grabs the lenght/depth information from the phylip file and returns a dictionary with the tig name as the key and a tuple of (length, depth) as the value
    meta = {}
    lines = phylip.read_text().splitlines() # read all lines from the phylip file
    for line in lines[1:]: # skip the first line (header) and iterate over the rest of the lines
        parts = line.split() # split the line into parts
        if not parts:
            continue
        nm = parts[0] # get the sequence name
        m = RX.search(nm) # search for the pattern
        if not m:
            continue
        tig = m.group("tig") # get the tig name from the match
        bp = int(m.group("bp")) # get the length from the match
        depth = float(m.group("depth")) # get the depth from the match
        if tig not in meta or depth > meta[tig][1]: # if the tig is not in the dictionary or the depth is greater than the current depth, update the dictionary
            meta[tig] = (bp, depth) # update the dictionary with the new length and depth
    return meta # return the dictionary

def main():
    ap = argparse.ArgumentParser() 
    ap.add_argument("--approx_size", type=int, required=True)
    ap.add_argument("--cluster_dir", default="trycycler/cluster_001")
    ap.add_argument("--phylip", default="trycycler/contigs.phylip")
    ap.add_argument("--max_keep", type=int, default=26)
    ap.add_argument("--pct_list", default="0.08,0.12,0.20")
    ap.add_argument("--min_keep", type=int, default=3)
    ap.add_argument("--reject_dir_name", default="1_contigs_rejected")
    args = ap.parse_args()

    approx_size = args.approx_size
    cluster_dir = Path(args.cluster_dir)
    contig_dir = cluster_dir / "1_contigs"
    phylip = Path(args.phylip)
    max_keep = args.max_keep
    pct_list = [float(x) for x in args.pct_list.split(",") if x.strip()] # parse the percentage list

    reject_dir = cluster_dir / args.reject_dir_name # create the reject directory path
    reject_dir.mkdir(parents=True, exist_ok=True) 

    meta = parse_phylip(phylip) # parse the phylip file and get the metadata 
    #     meta = {
    #   "A_tig00000001": (1250000, 42.5),
    #   "B_tig00000002": (1240000, 38.1),
    #   "C_tig00000003": (50000, 120.0),
    # }

    fasta_files = sorted(contig_dir.glob("*.fasta")) # get all fasta files in the contig directory
    if not fasta_files:
        raise SystemExit(f"No contigs found in {contig_dir}")

    items = []
    missing = []
    for fp in fasta_files:
        tig = fp.stem
        if tig in meta:
            bp, depth = meta[tig]
            items.append((tig, fp, bp, depth))
        else:
            missing.append(tig)
            items.append((tig, fp, 0, 0.0))

    bps_nonzero = [bp for _, _, bp, _ in items if bp > 0] # get all non-zero lengths (1250000, 1240000, 50000)
    if not bps_nonzero: # if no non-zero lengths, use the approximate size as the center
        center = approx_size
    else: # if there are non-zero lengths, use the median
        med = statistics.median(bps_nonzero)
        # trust approx_size if median looks off by >10%
        center = approx_size if abs(med - approx_size) / max(approx_size, 1) > 0.10 else int(med)

    def filter_by_window(pct): # filter contigs by a window and seeing if their bp size is within the window, if it is not, then it is rejected
        lo = int(center * (1 - pct))
        hi = int(center * (1 + pct))
        kept = [it for it in items if lo <= it[2] <= hi] # keep contigs within the window
        return kept, lo, hi

    kept = items # initialize the list of kept contigs
    used_pct = None
    lo = hi = None
    for pct in pct_list: 
        kept2, lo, hi = filter_by_window(pct) # filter contigs by the current percentage
        if len(kept2) >= args.min_keep: # if the number of kept contigs is greater than or equal to the minimum number of contigs to keep (3), then use this percentage
            kept = kept2
            used_pct = pct
            break
    if used_pct is None: # if no percentage was used, then use all contigs
        kept = items
        used_pct = -1
        lo = hi = None

    def rank_key(it): # sort survivors by their distance from the approximate size, then by depth, then by length, and return a tuple of (distance from approx_size, -depth, -length) for sorting
        tig, fp, bp, depth = it
        return (abs(bp - approx_size) if bp > 0 else 10**12, -depth, -bp)

    kept_sorted = sorted(kept, key=rank_key)
    kept_final = kept_sorted[:max_keep] # keep the top max_keep contigs
    keep_names = set(tig for tig, *_ in kept_final) # get the names of the kept contigs

    report_rows = []
    for tig, fp, bp, depth in sorted(items, key=lambda x: x[0]): 
        keep = tig in keep_names # check if the contig is in the set of kept contigs
        if not keep: # if the contig is not in the set of kept contigs sort by reason for rejection, if it is outside the window, then it is rejected for being an outlier, otherwise it is rejected for being ranked out
            if used_pct != -1 and (bp < lo or bp > hi):
                reason = f"REJECT:length_outlier (window={lo}-{hi})"
            else:
                reason = "REJECT:ranked_out (cap_26)"
            fp.rename(reject_dir / fp.name)
        else:
            reason = "KEEP"
        report_rows.append((tig, bp, depth, "KEEP" if keep else "REJECT", reason))

    out = cluster_dir / "filter_report.tsv" # create the output file path
    with out.open("w") as f: # write the report to the output file
        f.write("tig\tbp\tdepth_x\tdecision\treason\n")
        for tig, bp, depth, decision, reason in report_rows: # write each row to the output file
            f.write(f"{tig}\t{bp}\t{depth:.3f}\t{decision}\t{reason}\n")

    print(f"[filter] approx_size={approx_size} center={center} pct={used_pct} kept={len(keep_names)} total={len(items)}") # print the filter results
    if missing:
        print("[filter] WARNING missing in contigs.phylip:", ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else ""))

if __name__ == "__main__":
    main()
