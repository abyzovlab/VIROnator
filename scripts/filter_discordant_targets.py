#!/usr/bin/env python3
"""
filter_discordant_targets.py
============================
Filters the merged final viral report TSV to identify candidate samples and viral
accessions passing Module 10 breakpoint discovery thresholds:
  - virus_mapped_reads >= min_viral_reads (default: 6)
  - viral_shannon_evenness_j > min_evenness_j (default: 0.2)

Outputs:
  1. Filtered sample list (for batchRun submission, e.g. config/samples_discordant_filtered.txt)
  2. Filtered passing-hits TSV (for fast per-sample lookup in Module 10 worker jobs)
"""

import argparse
import os
import sys


def find_col_idx(header_lower, candidates):
    """Returns index of the first matching column name (exact or substring fallback)."""
    for cand in candidates:
        if cand in header_lower:
            return header_lower.index(cand)
    for cand in candidates:
        for idx, col in enumerate(header_lower):
            if cand in col:
                return idx
    return -1


def strategy_matches(source_file, strategy):
    """Checks whether a report row's source_file matches the configured strategy filter."""
    if not strategy or strategy.lower() == "all":
        return True
    s_low = strategy.strip().lower()
    src = os.path.basename(source_file.strip()).lower() if source_file else ""
    if not src:
        return True

    if s_low in ("clean_flags", "clean.flags", "flags"):
        return "clean" in src and "flags" in src
    if s_low in ("clean_filtered", "clean_noflags", "noflags"):
        return "clean" in src and "flags" not in src and "filtered" in src
    if s_low == "clean":
        return "clean" in src
    if s_low in ("raw_flags", "raw.flags"):
        return "raw" in src and "flags" in src
    if s_low in ("raw_filtered", "raw_noflags"):
        return "raw" in src and "flags" not in src and "filtered" in src
    if s_low == "raw":
        return "raw" in src

    return s_low in src


def parse_float(val):
    try:
        if val is None:
            return None
        s = str(val).strip()
        if not s or s.upper() in ("NA", "NAN", "NONE", "."):
            return None
        return float(s)
    except ValueError:
        return None


def filter_master_report(report_path, min_viral_reads=6, min_evenness_j=0.2, report_strategy="clean_flags"):
    """
    Parses the merged final report TSV and returns a list of dicts for all hits passing:
      virus_mapped_reads >= min_viral_reads AND viral_shannon_evenness_j > min_evenness_j
    """
    if not report_path or not os.path.exists(report_path):
        raise FileNotFoundError(f"Merged final report TSV not found: {report_path}")

    passing_hits = []
    total_rows = 0

    with open(report_path, "r", encoding="utf-8", errors="replace") as f:
        header_line = ""
        for line in f:
            if line.strip():
                header_line = line.rstrip("\r\n")
                break
        if not header_line:
            return passing_hits, 0

        sep = "\t" if "\t" in header_line else ","
        header = [h.strip() for h in header_line.split(sep)]
        header_lower = [h.lower() for h in header]

        idx_sample = find_col_idx(header_lower, ["sample_id", "sample", "sample_name"])
        idx_virus = find_col_idx(header_lower, ["virus_accession", "accession", "virus_contig"])
        idx_reads = find_col_idx(header_lower, ["virus_mapped_reads", "mapped_reads", "read_count", "reads"])
        idx_j = find_col_idx(header_lower, ["viral_shannon_evenness_j", "shannon_evenness_j", "evenness_j"])
        idx_phase = find_col_idx(header_lower, ["phase"])
        idx_project = find_col_idx(header_lower, ["project"])
        idx_source = find_col_idx(header_lower, ["source_file", "cram_file", "source"])

        missing = []
        if idx_sample == -1:
            missing.append("sample_id")
        if idx_virus == -1:
            missing.append("virus_accession")
        if idx_reads == -1:
            missing.append("virus_mapped_reads")
        if idx_j == -1:
            missing.append("viral_shannon_evenness_j")
        if missing:
            raise ValueError(f"Required columns missing in {report_path}: {', '.join(missing)}")

        for line in f:
            if not line.strip():
                continue
            total_rows += 1
            parts = line.rstrip("\r\n").split(sep)
            if len(parts) <= max(idx_sample, idx_virus, idx_reads, idx_j):
                continue

            sample_id = parts[idx_sample].strip()
            virus_acc = parts[idx_virus].strip()
            if not sample_id or not virus_acc or virus_acc.lower() in ("none", "na", "null", "."):
                continue

            source_file = parts[idx_source].strip() if idx_source != -1 and idx_source < len(parts) else ""
            if not strategy_matches(source_file, report_strategy):
                continue

            reads_val = parse_float(parts[idx_reads])
            j_val = parse_float(parts[idx_j])
            if reads_val is None or j_val is None:
                continue

            # Strict threshold check: reads >= min_viral_reads AND J > min_evenness_j
            if reads_val >= float(min_viral_reads) and j_val > float(min_evenness_j):
                phase = parts[idx_phase].strip() if idx_phase != -1 and idx_phase < len(parts) else ""
                project = parts[idx_project].strip() if idx_project != -1 and idx_project < len(parts) else ""
                passing_hits.append({
                    "sample_id": sample_id,
                    "phase": phase,
                    "project": project,
                    "virus_accession": virus_acc,
                    "virus_mapped_reads": int(round(reads_val)),
                    "viral_shannon_evenness_j": j_val,
                    "source_file": source_file,
                })

    return passing_hits, total_rows


def format_sample_token(sample_id, phase, project):
    """Formats sample token for batchRun (PHASE+PROJECT+SAMPLE, PHASE+SAMPLE, or SAMPLE)."""
    p_clean = phase.strip() if phase else ""
    pr_clean = project.strip() if project else ""

    has_phase = bool(p_clean) and p_clean.lower() not in ("base", "none", "0", "unknown", "na")
    has_proj = bool(pr_clean) and pr_clean.lower() not in ("base", "none", "0", "unknown", "na")

    if has_phase and has_proj:
        return f"{p_clean}+{pr_clean}+{sample_id}"
    elif has_phase:
        return f"{p_clean}+{sample_id}"
    elif has_proj:
        return f"none+{pr_clean}+{sample_id}"
    return sample_id


def main():
    parser = argparse.ArgumentParser(
        description="Filter merged viral master report for Module 10 discordant/integration discovery."
    )
    parser.add_argument("--master-report", required=True, help="Path to merged final viral report TSV")
    parser.add_argument("--report-strategy", default="clean_flags", help="Source strategy filter (clean_flags, clean_filtered, clean, raw, all)")
    parser.add_argument("--min-viral-reads", type=int, default=6, help="Minimum virus_mapped_reads (>= N, default: 6)")
    parser.add_argument("--min-evenness-j", type=float, default=0.2, help="Minimum viral_shannon_evenness_j (> J, default: 0.2)")
    parser.add_argument("--out-samples", required=True, help="Output path for filtered sample tokens list")
    parser.add_argument("--out-hits", required=True, help="Output path for filtered passing hits TSV")
    args = parser.parse_args()

    hits, total_rows = filter_master_report(
        args.master_report,
        min_viral_reads=args.min_viral_reads,
        min_evenness_j=args.min_evenness_j,
        report_strategy=args.report_strategy,
    )

    # Deduplicate (sample_id, phase, project, virus_accession), keeping max reads/J if multiple rows exist
    dedup_hits = {}
    for h in hits:
        key = (h["sample_id"], h["phase"], h["project"], h["virus_accession"])
        prev = dedup_hits.get(key)
        if prev is None or h["virus_mapped_reads"] > prev["virus_mapped_reads"]:
            dedup_hits[key] = h

    sorted_hits = sorted(
        dedup_hits.values(),
        key=lambda x: (x["phase"], x["project"], x["sample_id"], -x["virus_mapped_reads"], x["virus_accession"]),
    )

    # Collect unique ordered sample tokens
    seen_tokens = set()
    sample_tokens = []
    for h in sorted_hits:
        tok = format_sample_token(h["sample_id"], h["phase"], h["project"])
        if tok not in seen_tokens:
            seen_tokens.add(tok)
            sample_tokens.append(tok)

    if os.path.dirname(args.out_samples):
        os.makedirs(os.path.dirname(args.out_samples), exist_ok=True)
    if os.path.dirname(args.out_hits):
        os.makedirs(os.path.dirname(args.out_hits), exist_ok=True)

    with open(args.out_samples, "w", encoding="utf-8") as f_s:
        for tok in sample_tokens:
            f_s.write(tok + "\n")

    cols = ["sample_id", "phase", "project", "virus_accession", "virus_mapped_reads", "viral_shannon_evenness_j", "source_file"]
    with open(args.out_hits, "w", encoding="utf-8") as f_h:
        f_h.write("\t".join(cols) + "\n")
        for h in sorted_hits:
            f_h.write(
                f"{h['sample_id']}\t{h['phase']}\t{h['project']}\t{h['virus_accession']}\t"
                f"{h['virus_mapped_reads']}\t{h['viral_shannon_evenness_j']:.6f}\t{h['source_file']}\n"
            )

    print(f"[FILTER_DISCORDANT] Evaluated {total_rows} rows from: {args.master_report}")
    print(f"[FILTER_DISCORDANT] Criteria: strategy='{args.report_strategy}', reads >= {args.min_viral_reads}, J > {args.min_evenness_j}")
    print(f"[FILTER_DISCORDANT] Passing viral hits : {len(sorted_hits)}")
    print(f"[FILTER_DISCORDANT] Passing samples    : {len(sample_tokens)}")
    print(f"[FILTER_DISCORDANT] Sample list written: {args.out_samples}")
    print(f"[FILTER_DISCORDANT] Hits table written : {args.out_hits}")


if __name__ == "__main__":
    main()
