#!/usr/bin/env python3
import argparse
import pysam
import pandas as pd
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner

# BWA-MEM does not report deletions longer than ~100 bp in the CIGAR: it soft-clips the
# read at the deletion and aligns the far flank as a separate supplementary record.
# Soft-clipped read ends at least MIN_CLIP bases long are realigned to the same
# homoeologue and joined back on, with the skipped reference bases as a deletion.
MIN_CLIP = 15
MAX_CLIP_DIVERGENCE = 0.1  # max fraction of mismatched or gapped bases in a realigned clip

DETAIL_COLUMNS = ["Homoeologue", "Position", "Type", "Length", "Change", "Count", "Frequency (%)"]
ALLELE_COLUMNS = ["Homoeologue", "Sequence", "Count", "Frequency (%)"]


def make_clip_aligner():
    """Aligns a whole clip within a reference stretch, using BWA-MEM's default scores.
    Unaligned reference at either end is free: that is the deletion, or reference
    beyond the end of the read."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 1
    aligner.mismatch_score = -4
    aligner.open_gap_score = -6
    aligner.extend_gap_score = -1
    aligner.query_end_gap_score = 0
    return aligner


def realign_clip(aligner, clip, target):
    """
    Aligns a soft-clipped read end to a stretch of reference.
    Returns (pairs, first_target_pos, end_target_pos) in clip/target coordinates,
    or None if the clip is too short or does not match the reference closely enough.
    """
    if len(clip) < MIN_CLIP or not target:
        return None
    clip, target = clip.upper(), target.upper()
    t_blocks, q_blocks = aligner.align(target, clip)[0].aligned
    if len(t_blocks) == 0:
        return None

    pairs, diffs = [], 0
    t_prev, q_prev = int(t_blocks[0][0]), 0
    for (t0, t1), (q0, q1) in zip(t_blocks, q_blocks):
        t0, t1, q0, q1 = int(t0), int(t1), int(q0), int(q1)
        pairs += [(None, t) for t in range(t_prev, t0)]
        pairs += [(q, None) for q in range(q_prev, q0)]
        diffs += (t0 - t_prev) + (q0 - q_prev)
        for k in range(t1 - t0):
            pairs.append((q0 + k, t0 + k))
            diffs += target[t0 + k] != clip[q0 + k]
        t_prev, q_prev = t1, q1
    pairs += [(q, None) for q in range(q_prev, len(clip))]
    diffs += len(clip) - q_prev

    if diffs > MAX_CLIP_DIVERGENCE * len(clip):
        return None
    return pairs, int(t_blocks[0][0]), t_prev


def read_pairs(read, ref_seq, aligner):
    """
    (query_pos, ref_pos) pairs for a read, without its soft-clipped bases.
    A soft-clipped end that realigns further along the same homoeologue is joined on,
    so a large deletion split across primary and supplementary alignments is kept whole.
    """
    q_start, q_end = read.query_alignment_start, read.query_alignment_end
    r_start, r_end = read.reference_start, read.reference_end
    seq = read.query_sequence
    pairs = [p for p in read.get_aligned_pairs() if p[0] is None or q_start <= p[0] < q_end]

    left = realign_clip(aligner, seq[:q_start], ref_seq[:r_start])
    if left:
        clip_pairs, _, t_end = left
        pairs = clip_pairs + [(None, r) for r in range(t_end, r_start)] + pairs

    right = realign_clip(aligner, seq[q_end:], ref_seq[r_end:])
    if right:
        clip_pairs, t_start, _ = right
        pairs += [(None, r) for r in range(r_end, r_end + t_start)]
        pairs += [(None if q is None else q + q_end, None if t is None else t + r_end)
                  for q, t in clip_pairs]

    return pairs


def find_sgrna_cut_site(reference_fasta, sgrna_seq):
    """
    Finds the cut site (3bp upstream of PAM) for each homoeologue.
    Returns a dictionary of {ref_id: cut_site_coord}.
    """
    cut_sites = {}
    sgrna_len = len(sgrna_seq)
    
    for record in SeqIO.parse(reference_fasta, "fasta"):
        pos = record.seq.find(sgrna_seq)
        if pos != -1:
            cut_sites[record.id] = pos + sgrna_len - 3
            continue
        
        rc_sgrna = str(Seq(sgrna_seq).reverse_complement())
        pos = record.seq.find(rc_sgrna)
        if pos != -1:
            cut_sites[record.id] = pos + 3
            
    return cut_sites

def get_edit_status(bam_file, reference_fasta, cut_sites, window_size):
    """
    Parses BAM to count modified vs unmodified reads per homoeologue.
    Also returns detailed mutations and top allele sequences.
    """
    summary_results = []
    mutation_details = []
    allele_data = []
    
    ref_seqs = {record.id: str(record.seq) for record in SeqIO.parse(reference_fasta, "fasta")}
    sam_in = pysam.AlignmentFile(bam_file, "rb")
    aligner = make_clip_aligner()

    for ref_id, cut_pos in cut_sites.items():
        if ref_id not in ref_seqs:
            continue

        win_start = cut_pos - window_size
        win_end = cut_pos + window_size

        unmodified = 0
        modified = 0
        excluded = 0
        mutation_counts = {}
        allele_sequences = {} # sequence -> count

        # Fetch the whole homoeologue: the primary alignment of a read with a large
        # deletion can end before the window and only reach it once its clip is realigned.
        for read in sam_in.fetch(ref_id):
            if read.is_unmapped or read.is_secondary or read.is_supplementary: continue

            read_is_modified = False
            read_mutations = []

            pairs = read_pairs(read, ref_seqs[ref_id], aligner)

            # Find indices in pairs that correspond to our window
            window_pairs = [p for p in pairs if p[1] is not None and win_start <= p[1] <= win_end]

            if not window_pairs or window_pairs[0][1] > win_start or window_pairs[-1][1] < win_end:
                excluded += 1
                continue

            # Construct read's version of the window sequence
            full_window_seq = ""
            start_idx = -1
            for idx, p in enumerate(pairs):
                if p[1] == win_start:
                    start_idx = idx
                    break
            
            if start_idx == -1: continue

            curr_idx = start_idx
            while curr_idx < len(pairs):
                q_pos, r_pos = pairs[curr_idx]
                if r_pos is not None and r_pos > win_end:
                    break
                
                if q_pos is not None:
                    full_window_seq += read.query_sequence[q_pos]
                else:
                    full_window_seq += "-" # Deletion
                curr_idx += 1

            allele_sequences[full_window_seq] = allele_sequences.get(full_window_seq, 0) + 1

            # Mutation detection logic
            i = 0
            while i < len(pairs):
                q_pos, r_pos = pairs[i]
                if q_pos is None and r_pos is not None:
                    # Walk the whole deletion, so one that starts before the window is
                    # reported with its true start and length
                    del_start, del_len = r_pos, 0
                    while i < len(pairs) and pairs[i][0] is None and pairs[i][1] is not None:
                        del_len += 1
                        i += 1
                    if del_start <= win_end and del_start + del_len - 1 >= win_start:
                        read_mutations.append((del_start, "DEL", del_len, f"del_{del_len}bp"))
                        read_is_modified = True
                    continue
                if r_pos is not None and win_start <= r_pos <= win_end:
                    rb, qb = ref_seqs[ref_id][r_pos].upper(), read.query_sequence[q_pos].upper()
                    if rb != qb:
                        read_mutations.append((r_pos, "SNP", 1, f"{rb}>{qb}"))
                        read_is_modified = True
                elif r_pos is None and q_pos is not None:
                    prev_r = pairs[i-1][1] if i > 0 else None
                    next_r = pairs[i+1][1] if i < len(pairs) - 1 else None
                    if (prev_r is not None and win_start <= prev_r <= win_end) or \
                       (next_r is not None and win_start <= next_r <= win_end):
                        ins_pos, ins_seq, ins_len = (prev_r if prev_r is not None else next_r), "", 0
                        while i < len(pairs) and pairs[i][1] is None and pairs[i][0] is not None:
                            ins_seq += read.query_sequence[pairs[i][0]]
                            ins_len += 1
                            i += 1
                        read_mutations.append((ins_pos, "INS", ins_len, f"ins_{ins_seq}"))
                        read_is_modified = True
                        continue
                i += 1
            
            if read_is_modified:
                modified += 1
                for mut in set(read_mutations):
                    mutation_counts[mut] = mutation_counts.get(mut, 0) + 1
            else:
                unmodified += 1
        
        total = modified + unmodified
        summary_results.append({
            "Homoeologue": ref_id, "Total_Reads": total, "Unmodified_Reads": unmodified,
            "Modified_Reads": modified, "Efficiency": (modified / total * 100) if total > 0 else 0,
            "Excluded_Reads": excluded
        })

        for (pos, mtype, mlen, mchange), count in mutation_counts.items():
            mutation_details.append({
                "Homoeologue": ref_id, "Position": pos, "Type": mtype, "Length": mlen,
                "Change": mchange, "Count": count, "Frequency (%)": (count / total * 100) if total > 0 else 0
            })
            
        for seq, count in allele_sequences.items():
            allele_data.append({
                "Homoeologue": ref_id, "Sequence": seq, "Count": count,
                "Frequency (%)": (count / total * 100) if total > 0 else 0
            })
        
    sam_in.close()
    # Explicit columns, so a sample with no mutations still writes a TSV with a header
    return (pd.DataFrame(summary_results),
            pd.DataFrame(mutation_details, columns=DETAIL_COLUMNS),
            pd.DataFrame(allele_data, columns=ALLELE_COLUMNS))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Parse BAM for CRISPR edits.")
    parser.add_argument("--vcf", help="Input VCF file (optional)")
    parser.add_argument("--bam", required=True, help="Input BAM file")
    parser.add_argument("--ref", required=True, help="Reference FASTA")
    parser.add_argument("--sgrna", required=True, help="sgRNA sequence")
    parser.add_argument("--window", type=int, default=10, help="Quantification window size")
    parser.add_argument("--min_freq", type=float, default=1.0, help="Min freq (%) to report")
    parser.add_argument("--output", required=True, help="Output summary TSV")
    parser.add_argument("--output_details", required=True, help="Output details TSV")
    parser.add_argument("--output_alleles", required=True, help="Output alleles TSV")
    
    args = parser.parse_args()
    cut_sites = find_sgrna_cut_site(args.ref, args.sgrna)
    
    if not cut_sites:
        df_summary = pd.DataFrame(columns=["Homoeologue", "Total_Reads", "Unmodified_Reads", "Modified_Reads", "Efficiency", "Excluded_Reads"])
        df_details = pd.DataFrame(columns=DETAIL_COLUMNS)
        df_alleles = pd.DataFrame(columns=ALLELE_COLUMNS)
    else:
        df_summary, df_details, df_alleles = get_edit_status(args.bam, args.ref, cut_sites, args.window)
        
    df_summary.to_csv(args.output, sep="\t", index=False)
    
    if not df_details.empty:
        df_details = df_details[df_details["Frequency (%)"] >= args.min_freq]
        df_details.sort_values(["Homoeologue", "Position", "Count"], ascending=[True, True, False], inplace=True)
    df_details.to_csv(args.output_details, sep="\t", index=False)

    if not df_alleles.empty:
        df_alleles = df_alleles[df_alleles["Frequency (%)"] >= args.min_freq]
        df_alleles.sort_values(["Homoeologue", "Frequency (%)"], ascending=[True, False], inplace=True)
    df_alleles.to_csv(args.output_alleles, sep="\t", index=False)
