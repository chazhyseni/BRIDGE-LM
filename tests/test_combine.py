"""The combiner: exported trees agree with scikit-learn, gene-model columns have the documented meaning, and
`bridge combine` scores a synthetic genome end to end."""

from __future__ import annotations

import gzip
import json

import numpy as np
import pytest
from sklearn.ensemble import HistGradientBoostingClassifier

from bridge import combine, genes, synthetic
from bridge.cli import main
from bridge.encoders import build_encoder
from bridge.train import train_window_probe


def boosted(X, y, seed=0):
    return HistGradientBoostingClassifier(max_iter=40, max_leaf_nodes=7, min_samples_leaf=5, random_state=seed).fit(
        X, y
    )


def test_exported_trees_reproduce_sklearn_including_missing_values(rng):
    X = rng.normal(size=(3000, 6)).astype(np.float32)
    X[rng.random(X.shape) < 0.1] = np.nan
    y = np.nan_to_num(X[:, 0]) + np.nan_to_num(X[:, 2]) ** 2 + rng.normal(size=len(X)) > 1
    model = boosted(X, y)
    trees = combine.Trees.from_sklearn(model)
    assert np.allclose(trees.probability(X, step=700), model.predict_proba(X)[:, 1], atol=1e-12)


def test_combiner_round_trip_and_ranks(tmp_path, rng):
    X = rng.normal(size=(2000, 2)).astype(np.float32)
    y = X[:, 0] > 0.3
    columns = ["a", "b"]
    full = np.concatenate([X, combine.ranks(X)], axis=1)
    c = combine.Combiner(columns, [combine.Trees.from_sklearn(boosted(full, y, s)) for s in (0, 1)], {"target": "t"})
    c.save(tmp_path / "c")
    again = combine.Combiner.load(tmp_path / "c")
    table = {"a": X[:, 0], "b": X[:, 1]}
    assert again.names == ["a", "b", "a (rank)", "b (rank)"]
    assert np.array_equal(again.predict(table), c.predict(table))
    assert ((c.predict(table) > 0.5) == y).mean() > 0.97
    with pytest.raises(ValueError, match="not given: b"):
        c.predict({"a": X[:, 0]})
    r = combine.ranks(np.array([[3.0], [np.nan], [1.0], [2.0]], dtype=np.float32))[:, 0]
    assert np.isnan(r[1]) and np.allclose(r[[0, 2, 3]], [1.0, 1 / 3, 2 / 3])


GFF = """##gff-version 3
c1\tx\tgene\t1001\t3000\t.\t+\t.\tID=g1
c1\tx\tfive_prime_UTR\t1001\t1100\t.\t+\t.\tParent=g1
c1\tx\texon\t1001\t1600\t.\t+\t.\tParent=g1
c1\tx\tCDS\t1101\t1600\t.\t+\t0\tParent=g1
c1\tx\texon\t2501\t3000\t.\t+\t.\tParent=g1
c1\tx\tCDS\t2501\t3000\t.\t+\t0\tParent=g1
c1\tx\tgene\t6001\t7000\t.\t-\t.\tID=g2
c1\tx\texon\t6001\t7000\t.\t-\t.\tParent=g2
c1\tx\tCDS\t6001\t6900\t.\t-\t0\tParent=g2
"""


def test_gene_columns_of_a_tile(tmp_path):
    path = tmp_path / "genes.gff3"
    path.write_text(GFF)
    found, parts = genes.read_gene_models(path)
    assert found == [("c1", 1000, 3000, "+"), ("c1", 6000, 7000, "-")]
    start = np.arange(0, 8000, 500)
    X = genes.tile_features(found, parts, np.full(len(start), "c1"), start, start + 500)
    col = {name: X[:, k] for k, name in enumerate(genes.GENE_FEATURES)}
    assert col["d5"][2] == 0 and col["d5"][0] == 501 and col["d5"][13] == 0  # 5' ends at 1000 (+) and 6999 (-)
    assert col["signed5"][3] == 750 and col["signed5"][12] == 749  # downstream of each gene's own 5' end
    assert col["signed5"][1] == -250 and col["signed5"][14] == -251  # upstream of it
    assert np.allclose(col["utr5"][2], 100 / 500) and np.allclose(col["cds"][2], 400 / 500)
    assert np.isclose(col["intron"][3], 0.8) and col["intron"][4] == 1 and col["intron"][5] == 0  # intron: 1600-2500
    assert col["genic"][2] == 1 and col["genic"][7] == 0
    assert col["d_gene"][2] == 0 and col["d_gene"][7] == 500 and col["d_gene"][10] == 501
    assert col["d_cds"][2] == 0 and col["d_cds"][13] == 0 and col["d_cds"][15] == 601  # CDS 5' ends: 1100, 2500, 6899
    assert set(col["genes_100kb"]) == {2}
    with pytest.raises(ValueError, match="no gene with a strand"):
        (tmp_path / "empty.gff3").write_text("##gff-version 3\n")
        genes.read_gene_models(tmp_path / "empty.gff3")


def test_transcript_starts_and_their_distance(tmp_path):
    path = tmp_path / "annotation.gtf"
    path.write_text(
        'c1\tsrc\ttranscript\t1001\t3000\t.\t+\t.\tgene_id "a";\n'
        'c1\tsrc\texon\t1001\t1500\t.\t+\t.\tgene_id "a";\n'
        'c1\tsrc\ttranscript\t6001\t7000\t.\t-\t.\tgene_id "b";\n'
    )
    starts = genes.read_transcript_starts(path)
    assert {c: v.tolist() for c, v in starts.items()} == {"c1": [1000, 6999]}  # 5' end of the minus strand is its end
    start = np.array([0, 500, 1000, 1500, 6500, 7000, 0])
    chrom = np.array(["c1"] * 6 + ["c2"])
    d = genes.start_distance(starts, chrom, start, start + 500)
    assert d.tolist() == [501, 1, 0, 500, 0, 1, genes.FAR]  # 0 inside the tile; a chromosome without starts is far
    (tmp_path / "exons.gtf").write_text('c1\tsrc\texon\t1\t9\t.\t+\t.\tgene_id "a";\n')
    with pytest.raises(ValueError):
        genes.read_transcript_starts(tmp_path / "exons.gtf")


def test_describe_tiles_a_genome(tmp_path):
    fasta = tmp_path / "g.fa"
    tile = "ACGT" * 125
    fasta.write_text(f">a\n{tile}{'N' * 500}{'cg' * 250}{'A' * 499}\n>short\nACGT\n")
    tiles = combine.describe(fasta)
    assert list(tiles.chrom) == ["a", "a"] and list(tiles.start) == [0, 1000]  # the N tile and the tail are left out
    assert np.allclose(tiles.table["G+C"], [0.5, 1.0]) and np.allclose(tiles.table["masked"], [0.0, 1.0])
    assert np.allclose(tiles.table["CpG o/e"], [125 * 500 / (125 * 125), 250 * 500 / (250 * 250)])
    calls, threshold = combine.top_tiles(tiles, np.array([0.2, 0.9]), 0.5)
    assert calls == [("a", 1000, 1500, pytest.approx(0.9))] and 0.2 < threshold <= 0.9


def test_combine_scores_a_synthetic_genome(tmp_path, capsys):
    encoder = build_encoder("kmer")
    probe = train_window_probe(
        encoder, synthetic.window_table(150, window=500, seed=3), ["background", "element"], n_boot=10
    )
    probe.save(tmp_path / "detector")
    sequences, truth = synthetic.genome({"c1": 150_000, "c2": 100_000}, element_length=500, spacing=6000, seed=1)
    fasta, gff = tmp_path / "genome.fa", tmp_path / "genes.gff3"
    synthetic.write_genome(fasta, sequences)
    gff.write_text(
        "".join(
            f"{t.chrom}\tx\tgene\t{t.start + 251}\t{t.start + 3000}\t.\t+\t.\tID=g{k}\n" for k, t in enumerate(truth)
        )
    )

    tiles = combine.describe(fasta)
    combine.add_gene_columns(tiles, gff)
    from bridge.scan import Detector

    tiles.table["element score"] = combine.detector_scores(Detector.load(tmp_path / "detector"), fasta, "element")
    columns = ["element score", "G+C", "gene d5", "gene signed5"]
    X = np.stack([tiles.table[c] for c in columns], axis=1)
    y = np.array(
        [
            any(
                t.chrom == c and t.start < s + 500 and s < t.end and min(t.end, s + 500) - max(t.start, s) >= 250
                for t in truth
            )
            for c, s in zip(tiles.chrom, tiles.start)
        ]
    )
    assert 20 < y.sum() < 60
    train = tiles.chrom == "c1"
    full = np.concatenate([X, combine.ranks(X)], axis=1)
    meta = {
        "name": "demo",
        "target": "element",
        "detectors": {"element score": [str(tmp_path / "detector"), "element"]},
    }
    combine.Combiner(columns, [combine.Trees.from_sklearn(boosted(full[train], y[train]))], meta).save(
        tmp_path / "demo"
    )

    out = tmp_path / "out"
    code = main(
        [
            "combine",
            "--fasta",
            str(fasta),
            "--genes",
            str(gff),
            "--combiner",
            str(tmp_path / "demo"),
            "--out",
            str(out),
            "--call-fraction",
            "0.05",
            "--device",
            "cpu",
        ]
    )
    assert code == 0 and json.loads(capsys.readouterr().out)["tiles"] == len(tiles.start)
    rows = [line.rstrip("\n").split("\t") for line in gzip.open(out / "tiles.tsv.gz", "rt")]
    assert rows[0][:4] == ["chrom", "start", "end", "element"] and len(rows) == len(tiles.start) + 1
    score = np.array([float(r[3]) for r in rows[1:]])
    held = ~train
    assert score[held][y[held]].min() > score[held][~y[held]].max()  # every planted tile of the unseen chromosome first
    called = [line.split("\t") for line in open(out / "element.bed")]
    assert all(len(c) == 6 and c[3] == "element" for c in called)
    assert all(c[4].isdigit() and 0 <= int(c[4]) <= 1000 for c in called)  # BED scores are integers
    assert {c[5].strip() for c in called} == {"."}  # only start-site calls carry a strand
    assert sum(1 for line in open(out / "element.bedgraph")) == len(tiles.start)
    assert json.loads((out / "combine.json").read_text())["element"]["calls"] == len(called)

    # Arguments are checked before any detector runs, and the two ways of naming one target twice are refused.
    for bad in (0.0, 1.0, 1.5):
        with pytest.raises(ValueError, match="between 0 and 1"):
            combine.run(fasta, tmp_path / "bad", [tmp_path / "demo"], genes=gff, call_fraction=bad, device="cpu")
    assert not (tmp_path / "bad").exists()
    with pytest.raises(ValueError, match="same target"):
        combine.run(fasta, tmp_path / "bad", [tmp_path / "demo", tmp_path / "demo"], genes=gff, device="cpu")
    other = dict(meta, target="other", detectors={"element score": ["kmer-elsewhere", "element"]})
    combine.Combiner(columns, [combine.Trees.from_sklearn(boosted(full[train], y[train]))], other).save(
        tmp_path / "other"
    )
    with pytest.raises(ValueError, match="different detectors"):
        combine.run(fasta, tmp_path / "bad", [tmp_path / "demo", tmp_path / "other"], genes=gff, device="cpu")

    # Sequence names: a warning when some gene models lie on a sequence the genome does not have, an error when all do.
    renamed = tmp_path / "renamed.gff3"
    renamed.write_text(gff.read_text().replace("c2\t", "chr2\t"))
    with pytest.warns(UserWarning, match="chr2"):
        combine.add_gene_columns(combine.describe(fasta), renamed)
    renamed.write_text(gff.read_text().replace("c2\t", "chr2\t").replace("c1\t", "chr1\t"))
    with pytest.raises(ValueError, match="names match"):
        combine.add_gene_columns(combine.describe(fasta), renamed)


def test_gene_models_from_untidy_files(tmp_path):
    path = tmp_path / "genes.gff3"
    path.write_text(
        "##gff-version 3\r\n"
        "c1\tx\tgene\t1\t500\t.\t+\t.\tID=a\r\n"
        "c1\tx\tCDS\t1\t500\t.\t+\t0\tParent=a\r\n"
        "c1\tx\tgene\t2001\t3000\t.\t.\t.\tID=unstranded\r\n"
        "c1\tx\tgene\t4001\t5000\t.\t-\t.\tID=b\r\n"
        "c1\tx\texon\t4001\t4250\t.\t-\t.\tParent=b\r\n"
        "##FASTA\r\n>c1\r\nACGT\r\n"
    )
    found, parts = genes.read_gene_models(path)
    assert found == [
        ("c1", 0, 500, "+"),
        ("c1", 4000, 5000, "-"),
    ]  # the unstranded gene and the FASTA part are left out
    start = np.arange(0, 5000, 500)
    X = genes.tile_features(found, parts, np.full(len(start), "c1"), start, start + 500)
    col = {name: X[:, k] for k, name in enumerate(genes.GENE_FEATURES)}
    assert col["cds"][0] == 1 and col["intron"][0] == 0  # a gene given without exons has no known intron
    assert col["intron"][8] == 0.5 and col["intron"][9] == 1  # one with exons has: 4250-5000
    assert col["genic"][4] == 0  # nothing is assumed about the unstranded gene


def test_a_genome_without_a_scorable_tile_is_refused(tmp_path):
    fasta = tmp_path / "n.fa"
    fasta.write_text(f">c1\n{'N' * 1500}\n")
    with pytest.raises(ValueError, match="nothing to score"):
        combine.describe(fasta)


def test_gene_models_of_other_tools(tmp_path):
    def write(name, rows):
        path = tmp_path / name
        path.write_text("".join("\t".join(str(v) for v in row) + "\n" for row in rows))
        return path

    def gtf(gene, transcript):
        return f'gene_id "{gene}"; transcript_id "{transcript}";'

    # GTF without gene rows. Gene A (+): two isoforms; the one with the longer coding sequence stands for it.
    # Gene B (-): its 5' end is its highest coordinate. Gene C has no coding sequence, so no 5' UTR.
    path = write(
        "models.gtf",
        [
            ("c1", "x", "exon", 101, 300, ".", "+", ".", gtf("A", "A.1")),
            ("c1", "x", "exon", 501, 900, ".", "+", ".", gtf("A", "A.1")),
            ("c1", "x", "CDS", 251, 300, ".", "+", "0", gtf("A", "A.1")),
            ("c1", "x", "CDS", 501, 800, ".", "+", "1", gtf("A", "A.1")),
            ("c1", "x", "exon", 151, 300, ".", "+", ".", gtf("A", "A.2")),
            ("c1", "x", "CDS", 281, 300, ".", "+", "0", gtf("A", "A.2")),
            ("c1", "x", "exon", 2001, 2400, ".", "-", ".", gtf("B", "B.1")),
            ("c1", "x", "exon", 2601, 2900, ".", "-", ".", gtf("B", "B.1")),
            ("c1", "x", "CDS", 2101, 2400, ".", "-", "0", gtf("B", "B.1")),
            ("c1", "x", "CDS", 2601, 2700, ".", "-", "0", gtf("B", "B.1")),
            ("c1", "x", "exon", 4001, 4500, ".", "+", ".", gtf("C", "C.1")),
        ],
    )
    found, parts = genes.read_gene_models(path)
    assert sorted(found) == [("c1", 100, 900, "+"), ("c1", 2000, 2900, "-"), ("c1", 4000, 4500, "+")]

    # An isoform with a shorter coding sequence that begins further upstream (an alternative promoter) does not
    # move the gene: span, exons and 5' UTR all describe the chosen transcript, on either strand.
    promoters = write(
        "promoters.gff3",
        [
            ("c1", "x", "gene", 1, 2000, ".", "+", ".", "ID=p"),
            ("c1", "x", "mRNA", 601, 2000, ".", "+", ".", "ID=p.long;Parent=p"),
            ("c1", "x", "exon", 601, 2000, ".", "+", ".", "Parent=p.long"),
            ("c1", "x", "CDS", 701, 1900, ".", "+", "0", "Parent=p.long"),
            ("c1", "x", "mRNA", 1, 2000, ".", "+", ".", "ID=p.up;Parent=p"),
            ("c1", "x", "exon", 1, 100, ".", "+", ".", "Parent=p.up"),
            ("c1", "x", "exon", 1501, 2000, ".", "+", ".", "Parent=p.up"),
            ("c1", "x", "CDS", 1601, 1900, ".", "+", "0", "Parent=p.up"),
            ("c1", "x", "gene", 5001, 7000, ".", "-", ".", "ID=m"),
            ("c1", "x", "mRNA", 5001, 6400, ".", "-", ".", "ID=m.long;Parent=m"),
            ("c1", "x", "exon", 5001, 6400, ".", "-", ".", "Parent=m.long"),
            ("c1", "x", "CDS", 5101, 6300, ".", "-", "0", "Parent=m.long"),
            ("c1", "x", "mRNA", 5001, 7000, ".", "-", ".", "ID=m.up;Parent=m"),
            ("c1", "x", "exon", 5001, 5500, ".", "-", ".", "Parent=m.up"),
            ("c1", "x", "exon", 6901, 7000, ".", "-", ".", "Parent=m.up"),
            ("c1", "x", "CDS", 5101, 5400, ".", "-", "0", "Parent=m.up"),
        ],
    )
    spans, pieces = genes.read_gene_models(promoters)
    assert sorted(spans) == [("c1", 600, 2000, "+"), ("c1", 5000, 6400, "-")]
    assert sorted(pieces["five_prime_UTR"]) == [("c1", 600, 700, "+"), ("c1", 6300, 6400, "-")]
    assert sorted(pieces["exon"]) == [("c1", 600, 2000, "+"), ("c1", 5000, 6400, "-")]
    start = np.array([0, 500])
    X = genes.tile_features(spans, pieces, np.full(2, "c1"), start, start + 500)
    assert X[:, 0].tolist() == [101, 0]  # distance to the 5' end of the chosen transcript, not of the gene row

    # The same when transcripts have no rows of their own (a GTF of exon and CDS rows under a gene row).
    bare = tmp_path / "bare.gtf"
    rows = [
        ("gene", 1, 2000, 'gene_id "p";'),
        ("exon", 601, 2000, 'gene_id "p"; transcript_id "p.long";'),
        ("CDS", 701, 1900, 'gene_id "p"; transcript_id "p.long";'),
        ("exon", 1, 100, 'gene_id "p"; transcript_id "p.up";'),
        ("exon", 1501, 2000, 'gene_id "p"; transcript_id "p.up";'),
        ("CDS", 1601, 1900, 'gene_id "p"; transcript_id "p.up";'),
    ]
    bare.write_text("".join(f"c1\tx\t{kind}\t{a}\t{b}\t.\t+\t.\t{attributes}\n" for kind, a, b, attributes in rows))
    spans, pieces = genes.read_gene_models(bare)
    assert spans == [("c1", 600, 2000, "+")] and pieces["five_prime_UTR"] == [("c1", 600, 700, "+")]
    bare.write_text("".join(f"c1\tx\t{kind}\t{a}\t{b}\t.\t+\t.\t{attributes}\n" for kind, a, b, attributes in rows[:3]))
    assert genes.read_gene_models(bare)[0] == spans  # alone, the transcript has the same span
    assert sorted(parts["five_prime_UTR"]) == [("c1", 100, 250, "+"), ("c1", 2700, 2900, "-")]
    assert ("c1", 150, 300, "+") not in parts["exon"] and ("c1", 4000, 4500, "+") in parts["exon"]
    assert genes.read_stranded_starts(path) == [
        ("c1", 100, "+"),
        ("c1", 150, "+"),
        ("c1", 2899, "-"),
        ("c1", 4000, "+"),
    ]

    # GFF3 that states its 5' UTRs: they are used as given. Genes of another kind are left out with their transcripts.
    path = write(
        "models.gff3",
        [
            ("c1", "x", "gene", 101, 900, ".", "+", ".", "ID=g1"),
            ("c1", "x", "mRNA", 101, 900, ".", "+", ".", "ID=t1;Parent=g1"),
            ("c1", "x", "exon", 101, 900, ".", "+", ".", "Parent=t1"),
            ("c1", "x", "five_prime_UTR", 101, 200, ".", "+", ".", "Parent=t1"),
            ("c1", "x", "CDS", 301, 800, ".", "+", "0", "ID=c;Parent=t1"),
            ("c1", "x", "ncRNA_gene", 2001, 2500, ".", "+", ".", "ID=g2"),
            ("c1", "x", "lnc_RNA", 2001, 2500, ".", "+", ".", "ID=t2;Parent=g2"),
            ("c1", "x", "exon", 2001, 2500, ".", "+", ".", "Parent=t2"),
        ],
    )
    found, parts = genes.read_gene_models(path)
    assert found == [("c1", 100, 900, "+")] and parts["five_prime_UTR"] == [("c1", 100, 200, "+")]
    assert genes.read_stranded_starts(path) == [("c1", 100, "+"), ("c1", 2000, "+")]  # an annotation keeps both

    # AUGUSTUS: gene and transcript rows hold a bare identifier; no exon rows, the coding segments are the exons.
    path = write(
        "augustus.gff",
        [
            ("c1", "AUGUSTUS", "gene", 101, 900, ".", "-", ".", "g1"),
            ("c1", "AUGUSTUS", "transcript", 101, 900, ".", "-", ".", "g1.t1"),
            ("c1", "AUGUSTUS", "CDS", 101, 300, ".", "-", "0", gtf("g1", "g1.t1")),
            ("c1", "AUGUSTUS", "CDS", 501, 900, ".", "-", "0", gtf("g1", "g1.t1")),
        ],
    )
    found, parts = genes.read_gene_models(path)
    assert found == [("c1", 100, 900, "-")] and parts["five_prime_UTR"] == []
    assert sorted(parts["exon"]) == [("c1", 100, 300, "-"), ("c1", 500, 900, "-")]


# Two genes of BRAKER's own example output (github.com/Gaius-Augustus/BRAKER, example/results, commit f2de755):
# g164 of test1 without its intron rows (an AUGUSTUS transcript cut by the contig end, and a GeneMark isoform
# with no gene row of its own) and g14 of test3 (GeneMark: an mRNA row beside the transcript row, no exon rows).
BRAKER_EXAMPLE = """\
X6	AUGUSTUS	gene	1	824	.	+	.	g164
X6	AUGUSTUS	transcript	1	824	0.98	+	.	g164.t1
X6	AUGUSTUS	CDS	46	108	0.98	+	0	transcript_id "g164.t1"; gene_id "g164";
X6	AUGUSTUS	exon	46	108	.	+	.	transcript_id "g164.t1"; gene_id "g164";
X6	AUGUSTUS	CDS	198	375	1	+	0	transcript_id "g164.t1"; gene_id "g164";
X6	AUGUSTUS	exon	198	375	.	+	.	transcript_id "g164.t1"; gene_id "g164";
X6	AUGUSTUS	CDS	457	824	1	+	2	transcript_id "g164.t1"; gene_id "g164";
X6	AUGUSTUS	exon	457	824	.	+	.	transcript_id "g164.t1"; gene_id "g164";
X6	AUGUSTUS	stop_codon	822	824	.	+	0	transcript_id "g164.t1"; gene_id "g164";
X6	GeneMark.hmm3	transcript	216	824	.	+	.	g164.t2
X6	GeneMark.hmm3	start_codon	216	218	.	+	0	transcript_id "g164.t2"; gene_id "g164";
X6	GeneMark.hmm3	CDS	216	375	.	+	0	transcript_id "g164.t2"; gene_id "g164";
X6	GeneMark.hmm3	exon	216	375	0	+	.	transcript_id "g164.t2"; gene_id "g164";
X6	GeneMark.hmm3	CDS	457	824	.	+	2	transcript_id "g164.t2"; gene_id "g164";
X6	GeneMark.hmm3	exon	457	824	0	+	.	transcript_id "g164.t2"; gene_id "g164";
X6	GeneMark.hmm3	stop_codon	822	824	.	+	0	transcript_id "g164.t2"; gene_id "g164";
X1	GeneMark.hmm3	gene	59014	59486	.	-	.	g14
X1	GeneMark.hmm3	transcript	59014	59486	.	-	.	g14.t1
X1	GeneMark.hmm3	stop_codon	59014	59016	.	-	0	transcript_id "g14.t1"; gene_id "g14";
X1	GeneMark.hmm3	CDS	59014	59200	.	-	1	transcript_id "g14.t1"; gene_id "g14";
X1	GeneMark.hmm3	mRNA	59014	59486	.	-	.	transcript_id "g14.t1"; gene_id "g14";
X1	GeneMark.hmm3	intron	59201	59280	.	-	2	transcript_id "g14.t1"; gene_id "g14";
X1	GeneMark.hmm3	CDS	59281	59486	.	-	0	transcript_id "g14.t1"; gene_id "g14";
X1	GeneMark.hmm3	start_codon	59484	59486	.	-	0	transcript_id "g14.t1"; gene_id "g14";
"""


def test_braker_output_is_read_as_one_gene_per_locus(tmp_path):
    path = tmp_path / "braker.gtf"
    path.write_text(BRAKER_EXAMPLE)
    found, parts = genes.read_gene_models(path)
    # The transcript with the longer coding sequence stands for g164; its row, not its first exon, is the span.
    assert found == [("X6", 0, 824, "+"), ("X1", 59013, 59486, "-")]
    # The stop codon rows lie inside the coding segments and add none; without exon rows these are the exons.
    assert sorted(parts["CDS"]) == [
        ("X1", 59013, 59200, "-"),
        ("X1", 59280, 59486, "-"),
        ("X6", 45, 108, "+"),
        ("X6", 197, 375, "+"),
        ("X6", 456, 824, "+"),
    ]
    assert sorted(parts["exon"]) == sorted(parts["CDS"]) and parts["five_prime_UTR"] == []
    assert genes.read_stranded_starts(path) == [("X1", 59485, "-"), ("X6", 0, "+"), ("X6", 215, "+")]


def test_a_stop_codon_outside_the_coding_rows_extends_them(tmp_path):
    """Ensembl GTF ends the coding segment before the stop codon; the coding sequence includes it."""
    rows = [
        ("c1", "x", "transcript", 101, 900, ".", "+", ".", 'gene_id "g"; transcript_id "t";'),
        ("c1", "x", "exon", 101, 400, ".", "+", ".", 'gene_id "g"; transcript_id "t";'),
        ("c1", "x", "exon", 601, 900, ".", "+", ".", 'gene_id "g"; transcript_id "t";'),
        ("c1", "x", "CDS", 201, 400, ".", "+", "0", 'gene_id "g"; transcript_id "t";'),
        ("c1", "x", "CDS", 601, 697, ".", "+", "1", 'gene_id "g"; transcript_id "t";'),
        ("c1", "x", "stop_codon", 698, 700, ".", "+", "0", 'gene_id "g"; transcript_id "t";'),
    ]
    path = tmp_path / "ensembl.gtf"
    path.write_text("".join("\t".join(str(v) for v in row) + "\n" for row in rows))
    _, parts = genes.read_gene_models(path)
    assert sorted(parts["CDS"]) == [("c1", 200, 400, "+"), ("c1", 600, 700, "+")]


def test_calls_take_the_strand_of_the_start_inside_them():
    calls = [("c1", 0, 500, 0.9), ("c1", 1000, 2000, 0.8), ("c1", 3000, 3500, 0.7), ("c2", 0, 500, 0.6)]
    starts = [("c1", 499, "-"), ("c1", 1200, "+"), ("c1", 1900, "-"), ("c1", 3500, "+"), ("c2", 10, "+")]
    assert combine.call_strands(calls, starts) == ["-", ".", ".", "+"]  # both strands, or no start inside: unset
