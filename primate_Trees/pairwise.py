'''
pairwise.py - Compute pairwise distances and build a phylogenetic tree
'''
import sys, os, math, tempfile, subprocess
from itertools import combinations
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO, AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


# Run MUSCLE v5 to align two sequences
def run_muscle_v5(in_fa, out_fa, muscle="muscle.exe"):
    cmd = [muscle, "-align", in_fa, "-output", out_fa, "-quiet"]
    subprocess.run(cmd, check=True)

# Get the name to use in the phylogenetic tree from the FASTA header
def clean_id(s):
    # Use first token before whitespace, remove problematic chars
    return "".join(c if c.isalnum() or c in "_-." else "_" for c in s.split()[0])

# Check if a base is a nucleotide
def is_nt(b):
    return b in "ACGT"

# Check if a pair of bases is a transition
def is_transition(a, b):
    return (a, b) in {("A","G"),("G","A"),("C","T"),("T","C")}

# Compute Kimura 2-parameter distance
def k2p_distance(a_seq, b_seq):
    assert len(a_seq) == len(b_seq)
    P = Q = L = 0
    for a, b in zip(a_seq, b_seq):
        if a == "-" or b == "-":
            continue
        a = a.upper(); b = b.upper()
        if not (is_nt(a) and is_nt(b)):
            continue
        if a == b:
            L += 1
        else:
            if is_transition(a, b):
                P += 1
            else:
                Q += 1
            L += 1
    if L == 0:
        return 0.0
    P /= L; Q /= L
   
    t1 = 1 - 2*P - Q
    t2 = 1 - 2*Q
    if t1 > 0 and t2 > 0:
        return -0.5*math.log(t1) - 0.25*math.log(t2)
    p = P + Q
    t = 1 - (4.0/3.0)*p
    return (-0.75*math.log(t)) if t > 0 else 3.0

# Load a single FASTA record
def load_single_record(fa_path):
    rec_iter = SeqIO.parse(fa_path, "fasta")
    rec = next(rec_iter, None)
    if rec is None:
        raise ValueError(f"No FASTA records found in {fa_path}")
    return rec

# Compute pairwise distance between two FASTA files using MUSCLE
def pairwise_distance(fa1, fa2, muscle="muscle.exe"):
    r1 = load_single_record(fa1)
    r2 = load_single_record(fa2)
    name1 = clean_id(r1.id)
    name2 = clean_id(r2.id)
    with tempfile.TemporaryDirectory() as td:
        pair_in = os.path.join(td, "pair.fa")
        pair_out = os.path.join(td, "pair.aln.fa")
        with open(pair_in, "w") as fh:
            SeqIO.write([r1, r2], fh, "fasta")
        run_muscle_v5(pair_in, pair_out, muscle=muscle)
        aln = AlignIO.read(pair_out, "fasta")
        a_seq = str(aln[0].seq)
        b_seq = str(aln[1].seq)
        d = k2p_distance(a_seq, b_seq)
    return name1, name2, d

# Build a Neighbor-Joining tree from multiple FASTA files
def build_nj_tree(fasta_paths, muscle="muscle.exe", out_nwk="sixclades.nwk"):
    # Load ordered names from first record of each FASTA
    records = [load_single_record(p) for p in fasta_paths]
    names = [clean_id(r.id) for r in records]
    n = len(names)

    # Compute all pairwise distances into dictionary, storing both directions
    dist = {}
    for fa1, fa2 in combinations(fasta_paths, 2):
        n1, n2, d = pairwise_distance(fa1, fa2, muscle=muscle)
        n1, n2 = clean_id(n1), clean_id(n2)
        d = float(d)
        dist[(n1, n2)] = d
        dist[(n2, n1)] = d

    # Matrix
    matrix = []
    for i, ni in enumerate(names):
        row = []
        for j in range(i + 1):
            nj = names[j]
            if j == i:
                row.append(0.0)
            else:
                try:
                    row.append(dist[(ni, nj)])
                except KeyError:
                    raise KeyError(f"Missing distance for ({ni}, {nj}). Check clean_id() and pairwise output.")
        matrix.append(row)

    # Validate shape
    _validate_lower_triangle(names, matrix)

    # make the NJ tree
    dm = DistanceMatrix(names, matrix)
    tree = DistanceTreeConstructor().nj(dm)
    Phylo.write(tree, out_nwk, "newick")
    return out_nwk

# Validate the shape of the distance matrix
def _validate_lower_triangle(names, matrix):
    n = len(names)
    if len(matrix) != n:
        raise ValueError(f"Matrix row count {len(matrix)} != names {n}")
    for i, row in enumerate(matrix):
        if len(row) != i + 1:
            raise ValueError(f"Row {i} length {len(row)} != {i+1} (must include diagonal)")
        if abs(row[-1] - 0.0) > 1e-12:
            raise ValueError(f"Row {i} diagonal not zero: {row[-1]}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(f"Usage: {sys.argv[0]} FASTA1 FASTA2 ...")

    args = sys.argv[1:]
  
    out_nwk = args[0]
    fastas = args[1:]
    muscle = "muscle.exe"
    nwk_path = build_nj_tree(fastas, muscle=muscle, out_nwk=out_nwk)
    print(f"NJ tree written to {nwk_path}")
