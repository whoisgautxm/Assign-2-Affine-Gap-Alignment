#!/usr/bin/env python3
"""
Global Pairwise Sequence Alignment with Affine Gap Penalties (Gotoh Algorithm)
==============================================================================

Uses three dynamic-programming matrices (M, Ix, Iy) to perform Needleman-Wunsch
style global alignment where opening a gap costs more than extending one.

Dependencies:
    pip install biopython

Usage:
    python align.py --seq1 seq1.fasta --seq2 seq2.fasta \\
                    --match 1 --mismatch -1 --gap-open -10 --gap-extend -1
"""

import argparse
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

NEG_INF = float("-inf")


# ---------------------------------------------------------------------------
# FASTA Parsing (Biopython)
# ---------------------------------------------------------------------------

def parse_fasta(filepath: str) -> str:
    """Read a FASTA file using Biopython and return the sequence as an
    uppercase string."""
    try:
        record = SeqIO.read(filepath, "fasta")
        return str(record.seq).upper()
    except Exception as e:
        sys.exit(f"Error reading {filepath}: {e}")


# ---------------------------------------------------------------------------
# Gotoh Algorithm – Fill
# ---------------------------------------------------------------------------

def gotoh_fill(seq1: str, seq2: str,
               match: int, mismatch: int,
               gap_open: int, gap_extend: int):
    """
    Fill the three DP matrices and return (M, Ix, Iy, trace).

    M[i][j]  – best score where seq1[i-1] is aligned to seq2[j-1]
    Ix[i][j] – best score ending with a gap in seq2 (deletion from seq1)
    Iy[i][j] – best score ending with a gap in seq1 (insertion into seq1)

    Traceback matrix stores, for every (i, j), a tuple (source_matrix, direction)
    where source_matrix ∈ {'M', 'X', 'Y'} and direction ∈ {'diag', 'up', 'left'}.
    """
    m, n = len(seq1), len(seq2)

    # Allocate matrices
    M  = [[NEG_INF] * (n + 1) for _ in range(m + 1)]
    Ix = [[NEG_INF] * (n + 1) for _ in range(m + 1)]
    Iy = [[NEG_INF] * (n + 1) for _ in range(m + 1)]

    # trace[i][j] = (source_matrix, direction) for traceback
    trace = [[None] * (n + 1) for _ in range(m + 1)]

    # --- Initialization ---------------------------------------------------
    M[0][0] = 0

    for i in range(1, m + 1):
        Ix[i][0] = gap_open + i * gap_extend
        trace[i][0] = ("X", "up")

    for j in range(1, n + 1):
        Iy[0][j] = gap_open + j * gap_extend
        trace[0][j] = ("Y", "left")

    # --- Recurrence --------------------------------------------------------
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            # Score for aligning seq1[i-1] with seq2[j-1]
            s = match if seq1[i - 1] == seq2[j - 1] else mismatch

            # ── M: match / mismatch ──────────────────────────────────────
            m_candidates = [
                (M[i - 1][j - 1]  + s, "M"),
                (Ix[i - 1][j - 1] + s, "X"),
                (Iy[i - 1][j - 1] + s, "Y"),
            ]
            best_val, best_src = max(m_candidates, key=lambda x: x[0])
            M[i][j] = best_val

            # ── Ix: gap in seq2 (consume seq1, skip seq2) ────────────────
            ix_candidates = [
                (M[i - 1][j]  + gap_open + gap_extend, "M"),
                (Ix[i - 1][j] + gap_extend,            "X"),
            ]
            best_ix_val, best_ix_src = max(ix_candidates, key=lambda x: x[0])
            Ix[i][j] = best_ix_val

            # ── Iy: gap in seq1 (consume seq2, skip seq1) ────────────────
            iy_candidates = [
                (M[i][j - 1]  + gap_open + gap_extend, "M"),
                (Iy[i][j - 1] + gap_extend,            "Y"),
            ]
            best_iy_val, best_iy_src = max(iy_candidates, key=lambda x: x[0])
            Iy[i][j] = best_iy_val

            # ── Determine which matrix wins at (i, j) for traceback ──────
            overall = [
                (M[i][j],  "M"),
                (Ix[i][j], "X"),
                (Iy[i][j], "Y"),
            ]
            winner_val, winner_mat = max(overall, key=lambda x: x[0])

            if winner_mat == "M":
                trace[i][j] = (best_src, "diag")
            elif winner_mat == "X":
                trace[i][j] = (best_ix_src, "up")
            else:
                trace[i][j] = (best_iy_src, "left")

    return M, Ix, Iy, trace


# ---------------------------------------------------------------------------
# Traceback
# ---------------------------------------------------------------------------

def traceback(seq1: str, seq2: str, M, Ix, Iy, trace):
    """
    Follow the traceback pointers from (m, n) back to (0, 0) and return
    (aligned_seq1, aligned_seq2, score).
    """
    m, n = len(seq1), len(seq2)

    # Determine which matrix holds the best final score
    final_scores = [
        (M[m][n],  "M"),
        (Ix[m][n], "X"),
        (Iy[m][n], "Y"),
    ]
    score, current_mat = max(final_scores, key=lambda x: x[0])

    aligned1: list[str] = []
    aligned2: list[str] = []

    i, j = m, n

    while i > 0 or j > 0:
        if trace[i][j] is None:
            break

        src_mat, direction = trace[i][j]

        if direction == "diag":
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif direction == "up":
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:  # left
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    aligned1.reverse()
    aligned2.reverse()

    return "".join(aligned1), "".join(aligned2), score


# ---------------------------------------------------------------------------
# Pretty-Print Helper
# ---------------------------------------------------------------------------

def format_alignment(a1: str, a2: str, width: int = 60) -> str:
    """Return a formatted alignment string with a middle marker line."""
    mid = []
    for c1, c2 in zip(a1, a2):
        if c1 == c2:
            mid.append("|")
        elif c1 == "-" or c2 == "-":
            mid.append(" ")
        else:
            mid.append(".")
    midline = "".join(mid)

    lines: list[str] = []
    for start in range(0, len(a1), width):
        end = start + width
        lines.append(f"Seq1:  {a1[start:end]}")
        lines.append(f"       {midline[start:end]}")
        lines.append(f"Seq2:  {a2[start:end]}")
        lines.append("")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Global pairwise alignment with affine gap penalties (Gotoh algorithm)."
    )
    parser.add_argument("--seq1", required=True, help="Path to first FASTA file")
    parser.add_argument("--seq2", required=True, help="Path to second FASTA file")
    parser.add_argument("--match",      type=int, default=1,   help="Match score (default: 1)")
    parser.add_argument("--mismatch",   type=int, default=-1,  help="Mismatch penalty (default: -1)")
    parser.add_argument("--gap-open",   type=int, default=-10, help="Gap opening penalty (default: -10)")
    parser.add_argument("--gap-extend", type=int, default=-1,  help="Gap extension penalty (default: -1)")
    args = parser.parse_args()

    # Parse sequences using Biopython
    s1 = parse_fasta(args.seq1)
    s2 = parse_fasta(args.seq2)

    print(f"Sequence 1 ({len(s1)} bp): {args.seq1}")
    print(f"Sequence 2 ({len(s2)} bp): {args.seq2}")
    print(f"Parameters: match={args.match}, mismatch={args.mismatch}, "
          f"gap_open={args.gap_open}, gap_extend={args.gap_extend}")
    print("-" * 70)

    # Run alignment
    M, Ix, Iy, trace_mat = gotoh_fill(
        s1, s2, args.match, args.mismatch, args.gap_open, args.gap_extend
    )
    a1, a2, score = traceback(s1, s2, M, Ix, Iy, trace_mat)

    # Output
    print(f"\nAlignment Score: {score}\n")
    print(format_alignment(a1, a2))


if __name__ == "__main__":
    main()
