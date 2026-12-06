"""Quick checks without network: .venv/bin/python -m unittest -v test_pipeline"""
import unittest

import numpy as np

from classify_haplogroups import agreement
from ncbi import parse_fasta, parse_summary
from relabel_map import relabelled
from step8_differences import difference, encode, reference_of, varints
from step3_select import check_species, grouped
from step3_taxa import is_reversed, parse_features, parse_genbank
from step4_signatures import reverse_complement, signature
from step5_distances import Distances
from step6_mds import full_mds, landmark_mds
from tree_haplogroups import (GENOME, canonical, informative, kmer_distances, kmer_table, mutation_distances,
                              mutation_table, neighbour_joining, published_branches, rooted_at)

def sequences(count=40, length=3000, seed=3):
    """Variants of one sequence, like genomes of one species."""
    rng = np.random.default_rng(seed)
    base = rng.integers(0, 4, length)
    out = []
    for i in range(count):
        copy = base.copy()
        where = rng.choice(length, size=5 + i, replace=False)
        copy[where] = rng.integers(0, 4, len(where))
        out.append("".join("ACGT"[c] for c in copy))
    return out


class PipelineTest(unittest.TestCase):
    def test_relabelled_map_keeps_the_points(self):
        source = {"title": "T", "caption": "T#a#b", "labels": ["Index", "Acc", "Name", "Length", "Taxa"], "points": [
            [[1, 0], ["1", "AA1", "n", "9", '/haplogroup="H1" /country="Peru"']],
            [[2, 0], ["2", "BB2", "n", "9", ""]],
            [[3, 0], ["3", "CC3", "n", "9", '/haplogroup="U5"']]]}
        new = relabelled(source, {"AA1": ("L2a", 0.95), "BB2": ("M7", 0.9), "CC3": ("U5", 0.5)}, 0.8)
        self.assertEqual([g["color"] for g in new["legend"]], ["green", "red", "silver"])
        self.assertEqual([p[0] for p in new["points"]], [[1, 0], [2, 0], [3, 0]])
        self.assertEqual(new["points"][0][1][4], '/haplogroup="L2a" /submitted_haplogroup="H1" /country="Peru"')
        self.assertEqual(new["points"][2][1][4], '/submitted_haplogroup="U5"')
        self.assertEqual(new["caption"], "T, coloured by Haplogrep#a#b")
        self.assertEqual(source["points"][0][1][0], "1")

    def test_differences_hold_the_signatures(self):
        signatures = [signature(s, 9).astype(np.int32) for s in sequences(9)]
        indptr = np.cumsum([0] + [len(s) for s in signatures])
        reference = reference_of(np.concatenate(signatures), indptr, 9)
        for own in signatures:
            removed, added = difference(own, reference)
            again = np.union1d(np.setdiff1d(reference, removed), added)
            self.assertEqual(again.tolist(), own.tolist())
        self.assertEqual(varints([0, 127, 128, 300]), bytes([0, 127, 128, 1, 172, 2]))
        self.assertEqual(encode(np.array([5, 9]), np.array([2])), bytes([2, 1, 5, 4, 2]))

    def test_fasta_and_summary(self):
        self.assertEqual(parse_fasta(">AB123.2 Homo sapiens\nacgtn\nACGTA\n>gb|CD9.1| x\nAC\n"),
                         {"AB123": "ACGTNACGTA", "CD9": "AC"})
        record = parse_summary({"accessionversion": "AB123.2", "title": "Homo sapiens isolate A", "organism": "Homo sapiens",
                                "subtype": "isolate|country|haplogroup", "subname": "A|Peru|D1f"})
        self.assertEqual(record["accession"], "AB123")
        self.assertEqual(record["qualifiers"], {"organism": "Homo sapiens", "isolate": "A", "country": "Peru", "haplogroup": "D1f"})

    def test_signature_drops_unknown_bases(self):
        self.assertEqual(signature("AANAA", 2).tolist(), [0])
        self.assertEqual(signature("acgt", 2).tolist(), [1, 6, 11])

    def test_distances_equal_the_set_formula(self):
        signatures = [signature(s, 9) for s in sequences()]
        engine = Distances(np.concatenate(signatures), np.cumsum([0] + [len(s) for s in signatures]), 9)
        got = engine.rows(np.arange(len(signatures)))
        for i, a in enumerate(signatures):
            for j, b in enumerate(signatures):
                a_set, b_set = set(a.tolist()), set(b.tolist())
                self.assertAlmostEqual(float(got[i, j]), 1 - len(a_set & b_set) / len(a_set | b_set), places=6)

    def test_landmarks_with_every_point_equal_full_mds(self):
        cloud = np.random.default_rng(5).random((60, 6)) * [9, 7, 5, 4, 3, 2]
        distances = np.linalg.norm(cloud[:, None] - cloud[None], axis=2)
        full, _ = full_mds(distances)
        landmark, _ = landmark_mds(distances, np.arange(60))
        for axis in range(5):
            self.assertGreater(abs(np.corrcoef(full[:, axis], landmark[:, axis])[0, 1]), 0.9999)

    def test_other_strand_is_flipped_and_strangers_dropped(self):
        family = [{"accession": f"A{i}", "sequence": s} for i, s in enumerate(sequences(20))]
        family[3]["sequence"] = reverse_complement(family[3]["sequence"])
        stranger = {"accession": "X", "sequence": sequences(1, seed=99)[0]}
        kept, flipped, dropped = check_species(family + [stranger], 0.6)
        self.assertEqual(flipped, ["A3"])
        self.assertEqual(dropped, 1)
        self.assertEqual(len(kept), 20)

    def test_label_comparison(self):
        self.assertEqual(agreement("M30", "M30+16234"), "same")
        self.assertEqual(agreement("B4c", "B4c1b"), "Haplogrep is more detailed")
        self.assertEqual(agreement("H1e1a5", "H1e1a"), "submitter is more detailed")
        self.assertEqual(agreement("H3", "H20c"), "same major branch")
        self.assertEqual(agreement("L1b", "L3a"), "different major branch")

    def test_lineage_stops_before_the_references(self):
        text = ("LOCUS       NC_1\nACCESSION   NC_1 REGION: 1\nSOURCE      mitochondrion Squalus (dogfish)\n"
                "  ORGANISM  Squalus with a long\n            name (dogfish)\n            Eukaryota; Metazoa;\n            Squalus.\n"
                "REFERENCE   1\n  AUTHORS   Someone\n            continued; here.\nORIGIN\n        1 g\n//\n")
        self.assertEqual(parse_genbank(text),
                         {"NC_1": ("mitochondrion Squalus (dogfish)", ["Eukaryota", "Metazoa", "Squalus"])})

    def test_macro_groups_match_the_published_legend(self):
        records = [{"qualifiers": {"haplogroup": h}} for h in ["L2", "H1", "H2", "M7", "C4", "U5"]]
        args = type("Args", (), {"group": "macro", "min_count": 1})
        groups = grouped(records, args)
        self.assertEqual([(label, color) for label, color, _ in groups],
                         [("L (1)", "green"), ("H (2) / U (1)", "blue"), ("M (1) / C (1)", "red")])

    def test_neighbour_joining_finds_a_known_tree(self):
        # A random tree with branch lengths: its path lengths must give back exactly its branches.
        for seed in range(5):
            rng = np.random.default_rng(seed)
            n = 40
            clusters = [(1 << i, {i: 0.0}) for i in range(n)]
            distances, branches = np.zeros((n, n)), set()
            while len(clusters) > 1:
                a, b = (clusters.pop(int(rng.integers(len(clusters)))) for _ in range(2))
                left, right = ({i: d + edge for i, d in c[1].items()} for c, edge in ((a, rng.uniform(0.1, 1)), (b, rng.uniform(0.1, 1))))
                for i, x in left.items():
                    for j, y in right.items():
                        distances[i, j] = distances[j, i] = x + y
                clusters.append((a[0] | b[0], {**left, **right}))
                split = canonical(a[0] | b[0], (1 << n) - 1)
                if informative(split, n):
                    branches.add(split)
            self.assertEqual(neighbour_joining(distances)[0], branches)

    def test_published_tree_is_cut_to_the_sequences(self):
        nodes = {"A": (None, 1), "A1": ("A", 2), "A2": ("A", 1), "B": (None, 3), "B1": ("B", 1), "B2": ("B", 1)}
        branches, below = published_branches(nodes, ["A1", "A2", "B1", "B2"])
        self.assertEqual(list(branches), [0b1100])  # A | B, the one branch inside four sequences
        self.assertEqual(branches[0b1100][1], 4)  # both sides' mutations
        self.assertEqual(below["A"], 0b0011)

    def test_tree_is_hung_from_another_node(self):
        nodes = {"ref": (None, 0), "up": ("ref", 5), "root": ("up", 2), "other": ("up", 1), "far": ("root", 7)}
        self.assertEqual(rooted_at(nodes, "root"), {"root": (None, 0), "up": ("root", 2), "ref": ("up", 5),
                                                    "other": ("up", 1), "far": ("root", 7)})

    def test_tree_distances(self):
        found = [signature(s, 9) for s in sequences(8)]
        indptr = np.cumsum([0] + [len(s) for s in found])
        table = kmer_table(np.concatenate(found), indptr, list(range(8)))
        expected = Distances(np.concatenate(found), indptr, 9).rows(np.arange(8))
        self.assertTrue(np.allclose(kmer_distances(table, 9)[0], expected, atol=1e-6))
        changes, positions = mutation_table([{"73G", "263G"}, {"73G", "750G", "249d"}])
        self.assertEqual(sorted(positions.tolist()), [72, 248, 262, 749])
        self.assertAlmostEqual(float(mutation_distances(changes)[0, 1]) * GENOME, 3)
        doubled = (positions == 262).astype(float) * 2
        self.assertAlmostEqual(float(mutation_distances(changes, doubled)[0, 1]) * GENOME, 2)


class StrandTest(unittest.TestCase):
    FEATURES = (">Feature ref|NC_000001.1|\n"
                "512\t578\tgene\n\t\t\tlocus_tag\tX\n512\t578\ttRNA\n\t\t\tproduct\ttRNA-Pro\n"
                "650\t1793\tCDS\n\t\t\tproduct\tND1\n"
                "<2000\t>1900\tCDS\n1800\t1700\n"
                ">Feature ref|NC_000002.1|\n10\t5\tCDS\n")

    def test_strand_of_each_protein_gene(self):
        self.assertEqual(parse_features(self.FEATURES), {"NC_000001": (2, 1), "NC_000002": (1, 1)})

    def test_reversed_needs_ten_genes_and_most_on_complement(self):
        self.assertTrue(is_reversed(13, 12))
        self.assertFalse(is_reversed(13, 1))     # the usual vertebrate genome
        self.assertFalse(is_reversed(13, 5))
        self.assertFalse(is_reversed(5, 5))      # too few annotated genes to say


if __name__ == "__main__":
    unittest.main()
