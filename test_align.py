#!/usr/bin/env python3
"""
Test suite for the Affine Gap Alignment Tool (Gotoh Algorithm).
===============================================================

Tests:
  1. Gap alignment — seq1 has AAAA insertion, seq2 does not
  2. Identical sequences — perfect score, no gaps
  3. Completely different sequences — all mismatches
  4. Alternate scoring parameters
"""

import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(SCRIPT_DIR, "align.py")

PASS = 0
FAIL = 0


def check(condition: bool, label: str) -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  ✅  PASS — {label}")
    else:
        FAIL += 1
        print(f"  ❌  FAIL — {label}")


def run_align(seq1: str, seq2: str, match=1, mismatch=-1, gap_open=-10, gap_extend=-1):
    """Run the alignment tool and return (returncode, stdout, stderr)."""
    cmd = [
        sys.executable, TOOL,
        "--seq1", seq1, "--seq2", seq2,
        "--match", str(match), "--mismatch", str(mismatch),
        "--gap-open", str(gap_open), "--gap-extend", str(gap_extend),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    return result.returncode, result.stdout, result.stderr


def extract_score(stdout: str) -> int | None:
    """Extract the alignment score from tool output."""
    for line in stdout.splitlines():
        if "Alignment Score:" in line:
            try:
                return int(line.split(":")[-1].strip())
            except ValueError:
                return None
    return None


# ─── Test 1: Default gap alignment ────────────────────────────────────────

def test_gap_alignment():
    print("\n" + "=" * 60)
    print("TEST 1: Gap alignment (default params)")
    print("=" * 60)

    seq1 = os.path.join(SCRIPT_DIR, "seq1.fasta")
    seq2 = os.path.join(SCRIPT_DIR, "seq2.fasta")

    rc, stdout, stderr = run_align(seq1, seq2)
    print(stdout)
    check(rc == 0, "Tool ran without errors")

    score = extract_score(stdout)
    # 23 matches × 1 − (10 + 4×1) = 23 − 14 = 9
    expected = 9
    check(score == expected, f"Score = {score} (expected {expected})")
    check("----" in stdout, "Gap characters present in alignment")


# ─── Test 2: Identical sequences ──────────────────────────────────────────

def test_identical():
    print("\n" + "=" * 60)
    print("TEST 2: Identical sequences")
    print("=" * 60)

    seq1 = os.path.join(SCRIPT_DIR, "seq1.fasta")

    rc, stdout, stderr = run_align(seq1, seq1)
    check(rc == 0, "Tool ran without errors")

    score = extract_score(stdout)
    # 27 matches × 1 = 27
    check(score == 27, f"Score = {score} (expected 27)")
    # Check that no alignment line contains a gap character
    alignment_lines = [l for l in stdout.splitlines()
                       if l.startswith("Seq1:") or l.startswith("Seq2:")]
    has_gap = any("-" in line for line in alignment_lines)
    check(not has_gap, "No gaps in identical alignment")


# ─── Test 3: Alternate parameters ─────────────────────────────────────────

def test_alternate_params():
    print("\n" + "=" * 60)
    print("TEST 3: Alternate scoring (match=2, mismatch=-3, go=-5, ge=-2)")
    print("=" * 60)

    seq1 = os.path.join(SCRIPT_DIR, "seq1.fasta")
    seq2 = os.path.join(SCRIPT_DIR, "seq2.fasta")

    rc, stdout, stderr = run_align(seq1, seq2, match=2, mismatch=-3,
                                    gap_open=-5, gap_extend=-2)
    check(rc == 0, "Tool ran without errors")

    score = extract_score(stdout)
    # 23 matches × 2 − (5 + 4×2) = 46 − 13 = 33
    expected = 33
    check(score == expected, f"Score = {score} (expected {expected})")


# ─── Test 4: All mismatches ──────────────────────────────────────────────

def test_all_mismatches():
    print("\n" + "=" * 60)
    print("TEST 4: Completely different short sequences")
    print("=" * 60)

    # Create temporary FASTA files
    import tempfile
    tmp1 = os.path.join(SCRIPT_DIR, "_test_mm1.fasta")
    tmp2 = os.path.join(SCRIPT_DIR, "_test_mm2.fasta")

    try:
        with open(tmp1, "w") as f:
            f.write(">test1\nAAAAA\n")
        with open(tmp2, "w") as f:
            f.write(">test2\nTTTTT\n")

        rc, stdout, stderr = run_align(tmp1, tmp2)
        check(rc == 0, "Tool ran without errors")

        score = extract_score(stdout)
        # 5 mismatches × (-1) = -5
        expected = -5
        check(score == expected, f"Score = {score} (expected {expected})")
    finally:
        for f in [tmp1, tmp2]:
            if os.path.exists(f):
                os.unlink(f)


# ─── Main ─────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    test_gap_alignment()
    test_identical()
    test_alternate_params()
    test_all_mismatches()

    print("\n" + "=" * 60)
    total = PASS + FAIL
    print(f"RESULTS: {PASS}/{total} passed, {FAIL}/{total} failed")
    print("=" * 60)
    sys.exit(1 if FAIL > 0 else 0)
