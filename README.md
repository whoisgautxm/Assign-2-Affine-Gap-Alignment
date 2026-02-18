# DNA Sequence Alignment with Affine Gap Penalties

A Python implementation of the **Gotoh Algorithm** for global pairwise DNA sequence alignment with affine gap penalties.

## How It Works

Unlike simple constant-gap penalties, affine gap penalties model biological reality — where insertions/deletions often occur in chunks:

- **Gap Opening (d):** High cost to start a new gap
- **Gap Extension (e):** Lower cost to extend an existing gap

The algorithm maintains three dynamic-programming matrices simultaneously:

| Matrix | Meaning |
|---|---|
| **M[i][j]** | Best score ending with a match/mismatch |
| **Ix[i][j]** | Best score ending with a gap in sequence 2 |
| **Iy[i][j]** | Best score ending with a gap in sequence 1 |

## Dependencies

```bash
pip install biopython
```

## Quick Start

```bash
python3 align.py --seq1 seq1.fasta --seq2 seq2.fasta \
  --match 1 --mismatch -1 --gap-open -10 --gap-extend -1
```

### Arguments

| Flag | Description | Default |
|---|---|---|
| `--seq1` | Path to first FASTA file | *required* |
| `--seq2` | Path to second FASTA file | *required* |
| `--match` | Score for matching nucleotides | `1` |
| `--mismatch` | Penalty for mismatches | `-1` |
| `--gap-open` | Penalty for opening a new gap | `-10` |
| `--gap-extend` | Penalty for extending a gap | `-1` |

## Example Output

```
Sequence 1 (27 bp): seq1.fasta
Sequence 2 (23 bp): seq2.fasta
Parameters: match=1, mismatch=-1, gap_open=-10, gap_extend=-1
----------------------------------------------------------------------

Alignment Score: 9

Seq1:  ACGTACGTACGTACGTAAAACGTACGT
       ||||||||||||||||    |||||||
Seq2:  ACGTACGTACGTACGT----CGTACGT
```

## Running Tests

```bash
python3 test_align.py
```

The test suite validates 4 scenarios:

| Test | Expected Score | Validates |
|---|---|---|
| Gap alignment (default) | 9 | Correct affine gap handling |
| Identical sequences | 27 | Perfect match, no gaps |
| Alternate parameters | 33 | Parameter flexibility |
| All mismatches | -5 | Mismatch-only alignment |

## Verification

Compare your results against **LALIGN** (https://www.ebi.ac.uk/jdispatcher/psa/lalign):
1. Paste your test sequences
2. Set matching parameters (match, mismatch, gap penalties)
3. Scores and alignments should agree

## Project Structure

```
Assign-2/
├── align.py          # Main alignment tool
├── test_align.py     # Test suite
├── seq1.fasta        # Example sequence 1
├── seq2.fasta        # Example sequence 2
├── requirements.txt  # Dependencies
└── README.md
```
