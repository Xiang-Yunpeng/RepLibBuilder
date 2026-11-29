import os
import json
from .normalizer import TEDictionary, process_and_normalize_fasta
from .metrics import calculate_basic_metrics
from .tesorter_scorer import run_tesorter, diagnose_score_and_repair


def _validate_unique_ids(fasta_path):
    """Prevent FASTA records from overwriting each other in seq_info."""
    seen = set()
    with open(fasta_path, 'r') as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.startswith('>'):
                continue
            fields = line[1:].split()
            pure_id = fields[0].split('#', 1)[0] if fields else ''
            if not pure_id:
                raise ValueError(f"Empty FASTA identifier at {fasta_path}:{line_number}")
            if pure_id in seen:
                raise ValueError(f"Duplicate FASTA identifier {pure_id!r} in {fasta_path}")
            seen.add(pure_id)


def evaluate_library(software, fasta_path, out_subdir, args, te_dict=None):
    """Diagnose one source; return its repaired FASTA, report and repair plan.

    Dfam callers provide only uncurated primary families, with accession IDs
    and without derived buffer records. The source remains Dfam for both
    dictionary normalization and diagnostic headers.
    """
    _validate_unique_ids(fasta_path)
    os.makedirs(out_subdir, exist_ok=True)
    if te_dict is None:
        te_dict = TEDictionary(args.mapping)
    clean_fasta_path = os.path.join(out_subdir, f"{software}_clean.fa")
    cls_path = os.path.join(out_subdir, f"{software}.cls.tsv")

    print(f"\n---> Analyzing {software} Library...")
    print(f"  [{software}] 1. Normalizing labels and cleaning FASTA headers...")
    seq_info = process_and_normalize_fasta(fasta_path, clean_fasta_path, software, te_dict)

    print(f"  [{software}] 2. Calculating Pre-Repair Baseline Metrics...")
    pre_repair_metrics = calculate_basic_metrics(seq_info)

    if seq_info:
        print(f"  [{software}] 3. Executing TEsorter for diagnosis...")
        run_tesorter(clean_fasta_path, out_subdir, args.threads, args.te_db, software)
        if not os.path.isfile(cls_path):
            raise ValueError(f"TEsorter did not produce its classification file: {cls_path}")
    else:
        print(f"  [{software}] No retained families; skipping TEsorter.")

    print(f"  [{software}] 4. Applying Active Repair Rules & Track Scoring...")
    repair_plan, repair_stats, confidence_metrics = diagnose_score_and_repair(
        software, seq_info, cls_path if seq_info else '', te_dict
    )

    repaired_fasta_path = os.path.join(out_subdir, f"{software}_repaired.fa")
    print(f"  [{software}] 5. Generating finalized sequence library: {repaired_fasta_path}")
    repaired_seq_info = {}
    with open(clean_fasta_path, 'r') as fin, open(repaired_fasta_path, 'w') as fout:
        for line in fin:
            if line.startswith('>'):
                pure_id = line[1:].split()[0].split('#', 1)[0]
                plan = repair_plan[pure_id]
                fout.write(f">{plan['new_header']}\n")
                repaired_seq_info[plan['new_header']] = {
                    'length': seq_info[pure_id]['length'],
                    'norm_class': plan['new_class'],
                    'norm_superfam': plan['new_superfam'],
                    'tag': plan['tag']
                }
            else:
                fout.write(line)

    print(f"  [{software}] 6. Calculating Post-Repair Health Metrics...")
    post_repair_metrics = calculate_basic_metrics(repaired_seq_info)
    total_seqs = pre_repair_metrics['Yield']['Total_Sequences']
    corrected_count = repair_stats.get('Corrected', 0)
    repair_rate = round((corrected_count / total_seqs) * 100, 2) if total_seqs > 0 else 0.0
    report = {
        '1_Confidence_Index': confidence_metrics,
        '2_Repair_Statistics': {
            'Counts': repair_stats,
            'Repair_Rate_Percent': repair_rate
        },
        '3_Pre_Repair_Yield': pre_repair_metrics['Yield'],
        '4_Post_Repair_Yield': post_repair_metrics['Yield'],
        '5_Post_Repair_Lengths': post_repair_metrics['Lengths'],
        '6_Payload_Score_Percent': post_repair_metrics['Payload_Score']
    }
    return repaired_fasta_path, report, repair_plan


def run_evaluate_pipeline(args, dirs, final_report=None):
    """Evaluate de novo inputs and retain any reports supplied by the caller."""
    te_dict = TEDictionary(args.mapping)
    inputs = {
        'HiTE': getattr(args, 'hite', None),
        'EDTA': getattr(args, 'edta', None),
        'RM2': getattr(args, 'rm2', None)
    }
    if final_report is None:
        final_report = {}
    repaired_files = {}
    for software, fasta_path in inputs.items():
        if fasta_path:
            out_subdir = dirs.get(f"denovo_{software.lower()}")
            repaired_path, report, _ = evaluate_library(
                software, fasta_path, out_subdir, args, te_dict=te_dict
            )
            repaired_files[software.lower()] = repaired_path
            final_report[software] = report

    if final_report:
        report_path = os.path.join(dirs['report'], 'evaluation_report.json')
        with open(report_path, 'w') as handle:
            json.dump(final_report, handle, indent=4)
        print(f"\n[Info] Diagnostics saved to: {report_path}")
    return repaired_files
