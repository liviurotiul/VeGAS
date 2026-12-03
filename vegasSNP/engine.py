"""VegasSNP engine: runs bowtie2 / BWA-MEM, samtools and bcftools natively (no memory limits).

Everything here is standard library only. Alignment and variant calling are done by the
external programs; this module only orchestrates them, filters the VCF and serves
per-region data for the viewer.
"""
import gzip
import os
import re
import shutil
import subprocess
import threading
import time
from array import array

DEFAULTS = {
    "aligner": "bowtie2",
    "preset": "very-sensitive",  # same preset as the VeGAS assembly step
    "min_mapq": 10,
    "min_baseq": 13,  # bcftools mpileup default
    "min_depth": 5,
    "min_frac": 0.75,
    "min_qual": 20,
    "count_orphans": False,  # bcftools/samtools mpileup -A (standard behaviour: skip anomalous pairs)
    "bwa_k": None,
    "bwa_A": None,
    "bwa_B": None,
    "bwa_O": None,
    "bwa_E": None,
}
PRESETS = ("very-fast", "fast", "sensitive", "very-sensitive")
DETAIL_MAX = 10000  # max span (bp) for per-base data
REGION_CAP = 50000
MAX_REGION_READS = 6000


class PipelineError(Exception):
    pass


# ---------------------------------------------------------------- parameters
def clean_params(raw):
    raw = raw or {}
    p = dict(DEFAULTS)

    def num(key, typ, lo, hi, optional=False):
        v = raw.get(key)
        if v is None or v == "":
            if optional:
                p[key] = None
            return
        try:
            v = typ(v)
        except (TypeError, ValueError):
            raise PipelineError(f"Parametru invalid: {key}")
        if not (lo <= v <= hi):
            raise PipelineError(f"Parametru în afara limitelor: {key}")
        p[key] = v

    if raw.get("aligner") in ("bowtie2", "bwa"):
        p["aligner"] = raw["aligner"]
    if raw.get("preset") in PRESETS:
        p["preset"] = raw["preset"]
    num("min_mapq", int, 0, 255)
    num("min_baseq", int, 0, 93)
    num("min_depth", int, 1, 10**9)
    num("min_frac", float, 0.0, 1.0)
    num("min_qual", float, 0.0, 10**6)
    for k in ("bwa_k", "bwa_A", "bwa_B", "bwa_O", "bwa_E"):
        num(k, int, 0, 10**4, optional=True)
    p["count_orphans"] = bool(raw.get("count_orphans"))
    return p


def tool_info():
    def first_line(argv, pattern=None):
        exe = shutil.which(argv[0])
        if not exe:
            return None
        try:
            r = subprocess.run(argv, capture_output=True, text=True, timeout=20)
        except Exception:
            return "?"
        text = r.stdout + r.stderr
        if pattern:
            m = re.search(pattern, text)
            return m.group(1) if m else "?"
        return text.strip().splitlines()[0] if text.strip() else "?"

    return {
        "bowtie2": first_line(["bowtie2", "--version"], r"version (\S+)")
        if shutil.which("bowtie2-build")
        else None,
        "bwa": first_line(["bwa"], r"Version: (\S+)"),
        "samtools": first_line(["samtools", "--version"], r"samtools (\S+)"),
        "bcftools": first_line(["bcftools", "--version"], r"bcftools (\S+)"),
    }


# ---------------------------------------------------------------- parsing helpers
def variant_type(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(alt) > len(ref):
        return "INS"
    if len(alt) < len(ref):
        return "DEL"
    return "MNP"


def filter_vcf(text, min_qual, min_depth, min_frac):
    """Keep bcftools call records passing QUAL, depth and allele-fraction (FORMAT/AD) filters."""
    header, kept, records = [], [], []
    for line in text.split("\n"):
        if not line:
            continue
        if line[0] == "#":
            header.append(line)
            continue
        f = line.split("\t")
        if len(f) < 10:
            continue
        info = {}
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            info[k] = v if _ else True
        sample = dict(zip(f[8].split(":"), f[9].split(":")))
        try:
            gt = int(re.split(r"[/|]", sample.get("GT", "1"))[0])
        except ValueError:
            gt = 1
        try:
            ad = [int(x) for x in sample.get("AD", "").split(",") if x != ""]
        except ValueError:
            ad = []
        total = sum(ad)
        try:
            dp = int(info.get("DP")) if info.get("DP") not in (None, True) else total
        except ValueError:
            dp = total
        af = ad[gt] / total if total and gt < len(ad) else 1.0
        alts = f[4].split(",")
        alt = alts[max(0, gt - 1)]
        try:
            qual = float(f[5])
        except ValueError:
            continue
        if qual < min_qual or dp < min_depth or af < min_frac or alt == "<*>" or not gt:
            continue
        kept.append(line)
        records.append(
            {
                "chrom": f[0],
                "pos": int(f[1]),
                "ref": f[3],
                "alt": alt,
                "qual": round(qual),
                "dp": dp,
                "af": af,
                "type": variant_type(f[3], alt),
            }
        )
    return header, kept, records


def deleted_positions(records):
    """1-based reference positions removed by called deletions (must not be masked)."""
    out = set()
    for r in records:
        if len(r["ref"]) <= len(r["alt"]):
            continue
        for q in range(r["pos"] + len(r["alt"]), r["pos"] + len(r["ref"])):
            out.add((r["chrom"], q))
    return out


_ENDS = re.compile(r"\^.|\$", re.S)


def parse_pileup_bases(s, ref_base):
    """Parse the base column of `samtools mpileup` -> ([A,C,G,T,del], [insertion sequences])."""
    s = _ENDS.sub("", s)
    ins = []
    if "+" in s or "-" in s:
        out, i, n = [], 0, len(s)
        while i < n:
            ch = s[i]
            if ch in "+-":
                j = i + 1
                while j < n and s[j].isdigit():
                    j += 1
                length = int(s[i + 1 : j])
                if ch == "+":
                    ins.append(s[j : j + length].upper())
                i = j + length
            else:
                out.append(ch)
                i += 1
        s = "".join(out)
    s = s.upper()
    counts = [s.count("A"), s.count("C"), s.count("G"), s.count("T"), s.count("*") + s.count("#")]
    ref_base = ref_base.upper()
    if ref_base in "ACGT" and ref_base:
        counts["ACGT".index(ref_base)] += s.count(".") + s.count(",")
    return counts, ins


def parse_sam_read(line):
    f = line.rstrip("\n").split("\t")
    if len(f) < 11:
        return None
    flag = int(f[1])
    pos = int(f[3]) - 1
    span = 0
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
        if op in "MDN=X":
            span += int(n)
    seq = f[9].upper()
    qual = f[10] if f[10] != "*" else "I" * len(seq)
    return {
        "name": f[0],
        "pos": pos,
        "end": pos + span,
        "rev": bool(flag & 16),
        "mapq": int(f[4]),
        "cigar": f[5],
        "seq": seq,
        "qual": qual,
    }


def bin_depth(arr, start, end, n_bins):
    span = end - start
    n = max(1, min(n_bins, span))
    size = -(-span // n)
    depth = []
    p = start
    while p < end:
        q = min(end, p + size)
        depth.append(round(sum(arr[p:q]) / (q - p), 2))
        p = q
    return size, depth


# ---------------------------------------------------------------- job
class Job:
    def __init__(self, job_id, workdir, params, names):
        self.id = job_id
        self.dir = workdir
        self.params = params
        self.names = names  # original upload names (for download file names)
        self.state = "created"
        self.error = None
        self.log = []
        self.result = None
        self.contigs = []
        self.depth = {}
        self.lock = threading.Lock()
        self.created = time.time()

    def path(self, name):
        return os.path.join(self.dir, name)

    def note(self, msg):
        with self.lock:
            self.log.append(msg)

    def snapshot(self, since=0):
        with self.lock:
            return {
                "state": self.state,
                "error": self.error,
                "log": self.log[since:],
                "next": len(self.log),
                "result": self.result if self.state == "done" else None,
            }


def _tail(path_or_text, n=600):
    if os.path.exists(str(path_or_text)):
        with open(path_or_text, errors="replace") as fh:
            text = fh.read()
    else:
        text = str(path_or_text)
    return text.strip()[-n:]


def _run(argv, job, stdout_path=None, cwd=None):
    """Run one program (list argv, no shell). Raises PipelineError with stderr tail."""
    try:
        with open(stdout_path, "wb") if stdout_path else open(os.devnull, "wb") as out:
            r = subprocess.run(argv, stdout=out, stderr=subprocess.PIPE, cwd=cwd or job.dir)
    except FileNotFoundError:
        raise PipelineError(f"Programul {argv[0]} nu este instalat")
    if r.returncode != 0:
        raise PipelineError(f"{argv[0]} a eșuat: {r.stderr.decode(errors='replace').strip()[-600:]}")
    return r.stderr.decode(errors="replace")


def _run_pipe(argvs, job, stderr_files, stdout_path=None):
    """Run argv1 | argv2 | ...; stderr of each goes to its file."""
    procs, prev = [], None
    handles = [open(f, "wb") for f in stderr_files]
    out = open(stdout_path, "wb") if stdout_path else None
    try:
        for i, argv in enumerate(argvs):
            last = i == len(argvs) - 1
            try:
                p = subprocess.Popen(
                    argv,
                    stdin=prev.stdout if prev else None,
                    stdout=(out if last and out else (None if last else subprocess.PIPE)),
                    stderr=handles[i],
                    cwd=job.dir,
                )
            except FileNotFoundError:
                raise PipelineError(f"Programul {argv[0]} nu este instalat")
            if prev:
                prev.stdout.close()
            procs.append(p)
            prev = p
        codes = [p.wait() for p in procs]
    finally:
        for h in handles:
            h.close()
        if out:
            out.close()
    for argv, code, f in zip(argvs, codes, stderr_files):
        if code != 0:
            raise PipelineError(f"{argv[0]} a eșuat: {_tail(f)}")


def _is_gzip(path):
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _prepare_inputs(job):
    ref_up = job.path("ref.upload")
    if not os.path.exists(ref_up):
        raise PipelineError("Lipsește referința FASTA")
    with open(job.path("ref.fa"), "wb") as out:
        if _is_gzip(ref_up):
            with gzip.open(ref_up, "rb") as src:
                shutil.copyfileobj(src, out, 1 << 20)
        else:
            with open(ref_up, "rb") as src:
                shutil.copyfileobj(src, out, 1 << 20)
    os.remove(ref_up)
    reads = {}
    for kind in ("r1", "r2"):
        up = job.path(kind + ".upload")
        if os.path.exists(up):
            dest = kind + (".fastq.gz" if _is_gzip(up) else ".fastq")
            os.replace(up, job.path(dest))
            reads[kind] = dest
    if "r1" not in reads:
        raise PipelineError("Lipsește fișierul R1")
    return reads


def run_pipeline(job, threads):
    P = job.params
    t0 = time.time()
    n = str(max(1, threads))
    try:
        job.state = "running"
        reads = _prepare_inputs(job)
        info = tool_info()
        if not info["samtools"] or not info["bcftools"]:
            raise PipelineError("samtools și bcftools trebuie să fie instalate")
        aligner = P["aligner"]
        if not info.get(aligner):
            raise PipelineError(f"Aliniatorul {aligner} nu este instalat")

        _run(["samtools", "faidx", "ref.fa"], job)
        with open(job.path("ref.fa.fai")) as fh:
            job.contigs = [{"name": l.split("\t")[0], "len": int(l.split("\t")[1])} for l in fh if l.strip()]
        if not job.contigs:
            raise PipelineError("Referința FASTA este goală sau invalidă")

        if aligner == "bowtie2":
            job.note("bowtie2-build (indexarea referinței)...")
            _run(["bowtie2-build", "--threads", n, "-q", "ref.fa", "ref"], job)
            argv = ["bowtie2", "-x", "ref", f"--{P['preset']}", "-p", n]
            argv += ["-1", reads["r1"], "-2", reads["r2"]] if "r2" in reads else ["-U", reads["r1"]]
        else:
            job.note("bwa index...")
            _run(["bwa", "index", "ref.fa"], job)
            argv = ["bwa", "mem", "-t", n]
            for flag, key in (("-k", "bwa_k"), ("-A", "bwa_A"), ("-B", "bwa_B"), ("-O", "bwa_O"), ("-E", "bwa_E")):
                if P[key] is not None:
                    argv += [flag, str(P[key])]
            argv += ["ref.fa", reads["r1"]] + ([reads["r2"]] if "r2" in reads else [])

        job.note(f"{aligner}: aliniere + sortare...")
        os.makedirs(job.path("sorttmp"), exist_ok=True)
        _run_pipe(
            [argv, ["samtools", "sort", "-@", n, "-T", "sorttmp/s", "-o", "aln.bam", "-"]],
            job,
            [job.path("aligner.log"), job.path("sort.log")],
        )
        shutil.rmtree(job.path("sorttmp"), ignore_errors=True)
        _run(["samtools", "index", "aln.bam"], job)
        aligner_log = _tail(job.path("aligner.log"), 800)
        job.note(aligner_log)

        orphan = ["-A"] if P["count_orphans"] else []
        job.note("bcftools mpileup + call...")
        _run_pipe(
            [
                ["bcftools", "mpileup", *orphan, "-q", str(P["min_mapq"]), "-Q", str(P["min_baseq"]),
                 "-d", "100000", "-a", "FORMAT/AD", "-f", "ref.fa", "aln.bam"],
                ["bcftools", "call", "--ploidy", "1", "-mv", "-Ov"],
            ],
            job,
            [job.path("mpileup.log"), job.path("call.log")],
            stdout_path=job.path("calls.vcf"),
        )
        with open(job.path("calls.vcf")) as fh:
            header, kept, records = filter_vcf(fh.read(), P["min_qual"], P["min_depth"], P["min_frac"])
        filt = (
            f"##vegasSNP_filter=QUAL>={P['min_qual']};DP>={P['min_depth']};AF>={P['min_frac']};"
            f"mapq>={P['min_mapq']};baseQ>={P['min_baseq']}"
        )
        with open(job.path("variants.vcf"), "w") as fh:
            fh.write("\n".join(header[:-1] + [filt] + header[-1:] + kept) + "\n")
        _run(["bcftools", "view", "-Oz", "-o", "variants.vcf.gz", "variants.vcf"], job)
        _run(["bcftools", "index", "variants.vcf.gz"], job)

        job.note("samtools depth (acoperire + mascare consens)...")
        skip = deleted_positions(records)
        job.depth = {c["name"]: array("I", bytes(4 * c["len"])) for c in job.contigs}
        total = covered = 0
        with subprocess.Popen(
            ["samtools", "depth", "-aa", "-q", str(P["min_baseq"]), "-Q", str(P["min_mapq"]), "-d", "0", "aln.bam"],
            stdout=subprocess.PIPE, cwd=job.dir, text=True,
        ) as dp, open(job.path("mask.bed"), "w") as bed:
            for line in dp.stdout:
                chrom, pos, d = line.rstrip("\n").split("\t")
                pos, d = int(pos), int(d)
                job.depth[chrom][pos - 1] = d
                total += d
                if d >= P["min_depth"]:
                    covered += 1
                elif (chrom, pos) not in skip:
                    bed.write(f"{chrom}\t{pos - 1}\t{pos}\n")
        if dp.returncode != 0:
            raise PipelineError("samtools depth a eșuat")
        genome = sum(c["len"] for c in job.contigs)

        job.note("bcftools consensus...")
        cons = ["bcftools", "consensus", "-f", "ref.fa"]
        if os.path.getsize(job.path("mask.bed")) > 0:
            cons += ["-m", "mask.bed"]
        _run(cons + ["variants.vcf.gz"], job, stdout_path=job.path("consensus.fasta"))

        def count(flags):
            r = subprocess.run(["samtools", "view", "-c", *flags, "aln.bam"], capture_output=True, text=True, cwd=job.dir)
            return int(r.stdout.strip() or 0)

        job.result = {
            "stats": {
                "reads": count(["-F", "2304"]),
                "mapped": count(["-F", "2308"]),
                "variants": len(records),
                "mean_depth": total / genome if genome else 0,
                "breadth": covered / genome if genome else 0,
            },
            "records": records,
            "contigs": job.contigs,
            "params": P,
            "tools": {k: v for k, v in info.items() if v},
            "aligner_log": aligner_log,
            "seconds": time.time() - t0,
            "files": ["bam", "bai", "vcf", "fasta"],
        }
        job.state = "done"
        job.note(f"Gata în {time.time() - t0:.1f} s.")
    except PipelineError as e:
        job.error = str(e)
        job.state = "error"
    except Exception as e:  # keep the server alive, report the problem to the UI
        job.error = f"Eroare internă: {e}"
        job.state = "error"


# ---------------------------------------------------------------- region queries for the viewer
def _faidx(job, name, start, end):
    """Reference bases for 0-based [start, end)."""
    r = subprocess.run(
        ["samtools", "faidx", "ref.fa", f"{name}:{start + 1}-{end}"], capture_output=True, text=True, cwd=job.dir
    )
    if r.returncode != 0:
        raise PipelineError(r.stderr.strip()[-300:])
    return "".join(r.stdout.split("\n")[1:]).upper()


def region_data(job, ci, start, end, mode, want_reads=True, bins=2000):
    if job.state != "done":
        raise PipelineError("Analiza nu este terminată")
    if not (0 <= ci < len(job.contigs)):
        raise PipelineError("Contig invalid")
    c = job.contigs[ci]
    start = max(0, int(start))
    end = min(c["len"], int(end))
    if end <= start:
        raise PipelineError("Regiune invalidă")
    if mode == "bins":
        size, depth = bin_depth(job.depth[c["name"]], start, end, max(1, min(int(bins), 5000)))
        return {"ci": ci, "mode": "bins", "start": start, "end": end, "binSize": size, "depth": depth}
    if end - start > REGION_CAP:
        raise PipelineError("Regiune prea mare pentru vizualizare pe bază")
    P = job.params
    name = c["name"]
    region = f"{name}:{start + 1}-{end}"

    args = ["samtools", "mpileup", "-aa", "-B", "-q", str(P["min_mapq"]), "-Q", str(P["min_baseq"]),
            "-d", "10000000", "-f", "ref.fa", "-r", region, "aln.bam"]
    if P["count_orphans"]:
        args.insert(2, "-A")
    r = subprocess.run(args, capture_output=True, text=True, cwd=job.dir)
    if r.returncode != 0:
        raise PipelineError(r.stderr.strip()[-300:])
    counts = [0] * (5 * (end - start))
    ins = {}
    for line in r.stdout.split("\n"):
        if not line:
            continue
        f = line.split("\t")
        p0 = int(f[1]) - 1
        if not (start <= p0 < end):
            continue
        cnt, insertions = parse_pileup_bases(f[4] if len(f) > 4 else "", f[2])
        o = 5 * (p0 - start)
        counts[o : o + 5] = cnt
        for s in insertions:
            ins[(p0, s)] = ins.get((p0, s), 0) + 1

    out = {
        "ci": ci, "mode": "bases", "start": start, "end": end, "counts": counts,
        "ins": [[p, s, n] for (p, s), n in sorted(ins.items())], "reads": None, "tooMany": False,
    }
    ref_start, ref_end = start, end
    if want_reads:
        reads = []
        with subprocess.Popen(["samtools", "view", "-F", "2308", "aln.bam", region],
                              stdout=subprocess.PIPE, cwd=job.dir, text=True) as pr:
            for line in pr.stdout:
                rd = parse_sam_read(line)
                if rd:
                    reads.append(rd)
                if len(reads) > MAX_REGION_READS:
                    pr.kill()
                    break
        if len(reads) > MAX_REGION_READS:
            out["tooMany"] = True
        else:
            out["reads"] = reads
            for rd in reads:
                ref_start = min(ref_start, rd["pos"])
                ref_end = max(ref_end, rd["end"])
    ref_end = min(ref_end, c["len"])
    out["refStart"] = ref_start
    out["ref"] = _faidx(job, name, ref_start, ref_end)
    return out
