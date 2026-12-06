from __future__ import annotations

import itertools

import numpy as np
import pytest

from bridge.annotate import annotate_nearest_tss, read_tss
from bridge.motifs import Motif, read_motifs, scan_motifs, score_threshold
from bridge.scan import Element

MEME = """MEME version 4

ALPHABET= ACGT

MOTIF MA0001.1 TATA
letter-probability matrix: alength= 4 w= 4 nsites= 20 E= 0
 0.0 0.0 0.0 1.0
 1.0 0.0 0.0 0.0
 0.0 0.0 0.0 1.0
 1.0 0.0 0.0 0.0
URL http://example.org

MOTIF EBOX
letter-probability matrix: alength= 4 w= 6
0 1 0 0
1 0 0 0
0 0.5 0.5 0
0 0.5 0.5 0
0 0 0 1
0 0 1 0
"""

JASPAR = """>MA0002.1 GATA
A  [ 0 10  0 10 ]
C  [ 0  0  0  0 ]
G  [10  0  0  0 ]
T  [ 0  0 10  0 ]
"""


def test_read_meme_and_jaspar(tmp_path):
    (tmp_path / "m.meme").write_text(MEME)
    (tmp_path / "m.jaspar").write_text(JASPAR)
    meme = read_motifs(tmp_path / "m.meme")
    assert [(m.name, len(m)) for m in meme] == [("TATA", 4), ("EBOX", 6)]
    np.testing.assert_allclose(meme[0].probabilities[0], [0, 0, 0, 1])
    jaspar = read_motifs(tmp_path / "m.jaspar")
    assert jaspar[0].name == "GATA"
    np.testing.assert_allclose(jaspar[0].probabilities, np.eye(4)[[2, 0, 3, 0]])
    (tmp_path / "empty.txt").write_text("nothing here\n")
    with pytest.raises(ValueError):
        read_motifs(tmp_path / "empty.txt")


def test_threshold_matches_exhaustive_enumeration(rng):
    motif = Motif("random", rng.dirichlet(np.ones(4), size=5))
    log_odds = motif.log_odds()
    kmers = itertools.product(range(4), repeat=5)
    scores = np.array([sum(log_odds[i, b] for i, b in enumerate(kmer)) for kmer in kmers])
    for pvalue in (0.2, 0.05, 0.004):
        cutoff = score_threshold(log_odds, pvalue)
        achieved = np.mean(scores >= cutoff)
        assert achieved <= pvalue
        looser = np.mean(scores >= cutoff - 0.06)  # the grid is 0.01 bit per position
        assert looser > pvalue or achieved == looser
    with pytest.raises(ValueError):
        score_threshold(log_odds, 1.5)


def test_scan_reports_both_strands_with_offsets(tmp_path):
    (tmp_path / "m.jaspar").write_text(JASPAR)
    motifs = read_motifs(tmp_path / "m.jaspar")
    #            0123456789012345
    sequence = "CCGATACCNCTATCGC"  # GATA at 2 (+); TATC at 10 is GATA on the minus strand
    hits = scan_motifs(sequence, motifs, pvalue=0.01, offset=100)
    assert [(h.name, h.start, h.end, h.strand) for h in hits] == [("GATA", 102, 106, "+"), ("GATA", 110, 114, "-")]
    assert hits[0].score == pytest.approx(hits[1].score)
    assert scan_motifs("GAT", motifs) == [] and scan_motifs("GNTAGANA", motifs, pvalue=0.01) == []


def _gtf(tmp_path, body, name="genes.gtf"):
    path = tmp_path / name
    path.write_text(body)
    return path


def test_read_tss_from_gtf_and_gff3(tmp_path):
    gtf = _gtf(tmp_path, (
        '#!genome\n'
        'chr1\tsrc\tgene\t1001\t2000\t.\t+\t.\tgene_id "G1"; gene_name "ALPHA";\n'
        'chr1\tsrc\texon\t1001\t1100\t.\t+\t.\tgene_id "G1";\n'
        'chr1\tsrc\tgene\t5001\t6000\t.\t-\t.\tgene_id "G2";\n'))
    tss = read_tss(gtf)
    assert [(t.position, t.strand, t.gene) for t in tss["chr1"]] == [(1000, "+", "ALPHA"), (5999, "-", "G2")]
    gff = _gtf(tmp_path, "c\ts\tmRNA\t11\t20\t.\t+\t.\tID=tx1;Name=Beta\n", "a.gff3")
    assert read_tss(gff, feature="mRNA")["c"][0].gene == "Beta"
    with pytest.raises(ValueError, match="no 'gene' records"):
        read_tss(gff)


def test_nearest_tss_distance_sign_follows_gene_strand(tmp_path):
    tss = read_tss(_gtf(tmp_path, (
        'chr1\ts\tgene\t1001\t2000\t.\t+\t.\tgene_id "PLUS";\n'
        'chr1\ts\tgene\t5001\t6000\t.\t-\t.\tgene_id "MINUS";\n')))

    def annotate(start, end, chrom="chr1"):
        element = Element(chrom, start, end, "e", 1.0, 1.0, start)
        annotate_nearest_tss([element], tss)
        return element.annotations.get("nearest_gene"), element.annotations.get("tss_distance")

    assert annotate(900, 1100) == ("PLUS", 0)  # contains the TSS at 1000
    assert annotate(700, 900) == ("PLUS", -101)  # upstream of a + gene
    assert annotate(1200, 1300) == ("PLUS", 200)  # downstream of a + gene
    assert annotate(6100, 6200) == ("MINUS", -101)  # right of a - gene TSS is upstream
    assert annotate(5500, 5600) == ("MINUS", 400)  # inside the - gene body: downstream
    assert annotate(0, 10, chrom="chr9") == (None, None)
