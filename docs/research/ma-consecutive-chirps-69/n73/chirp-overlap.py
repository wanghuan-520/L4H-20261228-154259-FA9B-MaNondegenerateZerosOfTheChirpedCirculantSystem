"""Distinguish the order-73 chirp sets under affine relabeling."""
from collections import Counter

order = 73
residue_chirps = {value * value % order for value in range(order)}
consecutive_chirps = set(range(37))

def translate_overlap_histogram(chirps):
    return Counter(
        len(chirps & {(value + shift) % order for value in chirps})
        for shift in range(1, order)
    )

assert len(residue_chirps) == len(consecutive_chirps) == 37
first, second = map(translate_overlap_histogram, (residue_chirps, consecutive_chirps))
print("quadratic residues union zero:", first)
print("consecutive chirps:", second)
assert max(first) == 19 and max(second) == 36
