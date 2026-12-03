import os
import random
import shutil
import tempfile
import unittest

import engine

TOOLS = engine.tool_info()
HAVE_TOOLS = bool(TOOLS["bowtie2"] and TOOLS["samtools"] and TOOLS["bcftools"])


def parse(s, ref):
    return engine.parse_pileup_bases(s, ref)


class ParsingTests(unittest.TestCase):
    def test_pileup_counts(self):
        # matches (fwd/rev), mismatches 'a'/'T', a deletion placeholder, read start/end markers
        counts, ins = parse(".,.aT*^].$", "C")
        self.assertEqual(counts, [1, 4, 0, 1, 1])
        self.assertEqual(ins, [])

    def test_pileup_insertion_and_deletion_marks(self):
        # '+2TT' = insertion after this base; '-2GG' lists bases deleted after it (must not be counted)
        counts, ins = parse(".+2TT,-2GGA", "A")
        self.assertEqual(counts, [3, 0, 0, 0, 0])
        self.assertEqual(ins, ["TT"])

    def test_pileup_mapq_char_is_skipped(self):
        # the character after '^' is a mapping quality and may be '+' or '-'
        counts, _ = parse("^+.^-,", "G")
        self.assertEqual(counts, [0, 0, 2, 0, 0])

    def test_sam_read(self):
        r = engine.parse_sam_read("r1\t16\tchr\t3\t60\t2S3M1D2M1I1M\t*\t0\t0\tNNACGTACG\tIIIIIIII#\n")
        self.assertEqual((r["pos"], r["end"], r["rev"], r["mapq"]), (2, 2 + 3 + 1 + 2 + 1, True, 60))

    def test_filter_vcf(self):
        vcf = "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts",
                "chr\t5\t.\tA\tG\t200\t.\tDP=50\tGT:PL:AD\t1:255,0:2,48",
                "chr\t6\t.\tA\tG\t200\t.\tDP=50\tGT:PL:AD\t1:255,0:30,20",
                "chr\t7\t.\tA\tG\t5\t.\tDP=50\tGT:PL:AD\t1:255,0:0,50",
                "chr\t8\t.\tATT\tA\t100\t.\tINDEL;DP=40\tGT:PL:AD\t1:255,0:0,40",
                "chr\t9\t.\tA\tG\t100\t.\tDP=3\tGT:PL:AD\t1:255,0:0,3",
            ]
        )
        header, kept, recs = engine.filter_vcf(vcf, 20, 5, 0.75)
        self.assertEqual([(r["pos"], r["type"]) for r in recs], [(5, "SNP"), (8, "DEL")])
        self.assertEqual(len(header), 2)
        self.assertEqual(len(kept), 2)
        self.assertEqual(engine.deleted_positions(recs), {("chr", 9), ("chr", 10)})

    def test_bins(self):
        arr = engine.array("I", [10] * 50 + [20] * 50)
        size, depth = engine.bin_depth(arr, 0, 100, 10)
        self.assertEqual(size, 10)
        self.assertEqual(depth, [10.0] * 5 + [20.0] * 5)

    def test_params(self):
        p = engine.clean_params({"aligner": "bwa", "bwa_k": "", "min_mapq": "20", "count_orphans": True})
        self.assertEqual((p["aligner"], p["bwa_k"], p["min_mapq"], p["count_orphans"]), ("bwa", None, 20, True))
        with self.assertRaises(engine.PipelineError):
            engine.clean_params({"min_baseq": "abc"})
        with self.assertRaises(engine.PipelineError):
            engine.clean_params({"min_frac": 3})


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def simulate(workdir, n_pairs=4000, seed=7):
    rnd = random.Random(seed)
    ref = "".join(rnd.choice("ACGT") for _ in range(6000))
    s = list(ref)
    for p in (700, 1500, 2600):
        s[p] = "G" if s[p] == "A" else "A"
    s = "".join(s)
    s = s[:3000] + s[3004:]  # 4 bp deletion
    f1, f2 = [], []
    for i in range(n_pairs):
        L = 100
        fl = rnd.randint(200, 400)
        p = rnd.randint(0, len(s) - fl)
        frag = s[p : p + fl]
        q = "I" * L
        f1.append(f"@r{i}/1\n{frag[:L]}\n+\n{q}\n")
        f2.append(f"@r{i}/2\n{revcomp(frag[fl - L:])}\n+\n{q}\n")
    for name, content in (("ref", f">virus\n{ref}\n"), ("r1", "".join(f1)), ("r2", "".join(f2))):
        with open(os.path.join(workdir, name + ".upload"), "w") as fh:
            fh.write(content)
    return ref, s


@unittest.skipUnless(HAVE_TOOLS, "bowtie2/samtools/bcftools nu sunt instalate")
class PipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="vegassnp_test_")
        cls.ref, cls.sample = simulate(cls.dir)
        cls.job = engine.Job("t", cls.dir, engine.clean_params({}), {"r1": "x_R1.fastq"})
        engine.run_pipeline(cls.job, 4)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir, ignore_errors=True)

    def test_done(self):
        self.assertEqual(self.job.state, "done", self.job.error)

    def test_variants(self):
        got = [(r["pos"], r["type"]) for r in self.job.result["records"]]
        self.assertEqual([t for _, t in got], ["SNP", "SNP", "SNP", "DEL"])
        self.assertEqual([p for p, _ in got[:3]], [701, 1501, 2601])
        self.assertIn(got[3][0], (2999, 3000))  # bcftools left-aligns the deletion

    def test_consensus_matches_sample(self):
        with open(self.job.path("consensus.fasta")) as fh:
            cons = "".join(l.strip() for l in fh.read().split("\n")[1:])
        self.assertEqual(len(cons), len(self.sample))
        mism = sum(1 for a, b in zip(cons, self.sample) if a != "N" and a != b)
        self.assertEqual(mism, 0)

    def test_region_bases(self):
        d = engine.region_data(self.job, 0, 680, 720, "bases")
        self.assertEqual(d["mode"], "bases")
        self.assertEqual(len(d["counts"]), 5 * 40)
        o = 5 * (700 - 680)  # position 701 (1-based)
        alt = "G" if self.ref[700] == "A" else "A"
        self.assertGreater(d["counts"][o + "ACGT".index(alt)], 50)
        self.assertEqual(d["counts"][o + "ACGT".index(self.ref[700])], 0)
        self.assertTrue(d["reads"])
        self.assertEqual(d["ref"][700 - d["refStart"]], self.ref[700])

    def test_region_deletion_counts(self):
        d = engine.region_data(self.job, 0, 2995, 3010, "bases")
        o = 5 * (3001 - 2995)
        self.assertGreater(d["counts"][o + 4], 50)  # deletion placeholder at a deleted base

    def test_region_bins(self):
        d = engine.region_data(self.job, 0, 0, 6000, "bins", bins=100)
        self.assertEqual(d["mode"], "bins")
        self.assertEqual(len(d["depth"]), 100)
        self.assertGreater(max(d["depth"]), 50)

    def test_stats(self):
        s = self.job.result["stats"]
        self.assertEqual(s["reads"], 8000)
        self.assertEqual(s["mapped"], 8000)
        self.assertGreater(s["breadth"], 0.99)


if __name__ == "__main__":
    unittest.main()
