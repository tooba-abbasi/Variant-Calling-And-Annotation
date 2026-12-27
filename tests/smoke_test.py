#!/usr/bin/env python3
"""Exercise the shell workflow with mocked programs, not real genomic data."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]

MOCK = """#!/usr/bin/env python3
import gzip
import json
import os
from pathlib import Path
import sys

tool = Path(sys.argv[0]).name
args = sys.argv[1:]
with open(os.environ["MOCK_LOG"], "a") as log:
    log.write(json.dumps([tool, *args]) + "\\n")

def arg(flag):
    return args[args.index(flag)+1]

def output(path):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if str(p).endswith(".vcf.gz"):
        with gzip.open(p, "wt") as handle:
            handle.write("mock only\\n")
    else:
        p.write_text("mock only\\n")

if tool == "wget":
    output(arg("-O"))
elif tool == "samtools":
    if args[0] == "faidx":
        output(args[1] + ".fai")
    elif args[0] == "index":
        output(args[1] + ".bai")
    elif args[0] == "sort":
        assert "mock SAM" in sys.stdin.read()
        output(arg("-o"))
    elif args[0] == "view":
        assert Path(args[-2]).is_file()
        assert args[-1] == os.environ["MOCK_CONTIG"]
        output(arg("-o"))
    else:
        raise RuntimeError(args)
elif tool == "bwa":
    if args[0] == "index":
        for ext in ["amb", "ann", "bwt", "pac", "sa"]:
            output(arg("-p") + "." + ext)
    elif args[0] == "mem":
        assert Path(args[-3] + ".bwt").is_file()
        assert Path(args[-2]).is_file() and Path(args[-1]).is_file()
        assert arg("-R").startswith("@RG\\\\tID:")
        print("mock SAM")
    else:
        raise RuntimeError(args)
elif tool == "fastqc":
    output(Path(arg("-o")) / "mock_fastqc.html")
elif tool == "bcftools":
    assert args[0] == "view" and Path(args[args.index("-r")+2]).is_file()
    output(arg("-o"))
elif tool == "tabix":
    output(args[-1] + ".tbi")
elif tool == "gatk":
    for flag in ("-R", "-I", "-V", "--known-sites", "--bqsr-recal-file"):
        for index, value in enumerate(args):
            if value == flag:
                assert Path(args[index+1]).is_file(), (flag, args[index+1])
    if args[0] == "AnalyzeCovariates":
        output(arg("-plots"))
    else:
        output(arg("-O"))
        if args[0] == "MarkDuplicates":
            output(arg("-M"))
            output(str(Path(arg("-O")).with_suffix(".bai")))
elif tool == "perl":
    assert Path(args[0]).is_file()
    if args[0].endswith("convert2annovar.pl"):
        assert Path(args[-1]).is_file()
        print("mock avinput")
    elif args[0].endswith("table_annovar.pl"):
        assert Path(args[1]).is_file()
        output(arg("-out") + ".hg38_multianno.txt")
    else:
        raise RuntimeError(args)
else:
    raise RuntimeError(tool)
"""

def run_example(tmp, contig, sample, plots):
    root = tmp / "repo copy"
    root.mkdir()
    shutil.copytree(ROOT / "scripts_", root / "scripts_")
    work = tmp / "work with spaces"
    binaries = tmp / "bin"
    binaries.mkdir()
    log = tmp / "commands.jsonl"
    annovar = tmp / "annovar"
    db = annovar / "humandb"
    db.mkdir(parents=True)
    for name in ("convert2annovar.pl", "table_annovar.pl"):
        (annovar / name).write_text("mock only\n")
    for name in ("refGene", "avsnp150", "gnomad211_genome", "clinvar_20221231",
                 "cosmic70", "dbnsfp42a"):
        (db / f"hg38_{name}.txt").write_text("mock only\n")
    (db / "hg38_refGeneMrna.fa").write_text("mock only\n")
    reads = work / "samples"
    reads.mkdir(parents=True)
    for pair in (1, 2):
        (reads / f"{sample}_{pair}.fastq").write_text("mock only\n")
    (root / "config.env").write_text(
        f'WORK_DIR="{work}"\nSAMPLE="{sample}"\nCONTIG="{contig}"\n'
        f'ANNOVAR_HOME="{annovar}"\nANNOVAR_DB="{db}"\nBQSR_PLOTS={plots}\n'
    )
    for name in ("wget", "samtools", "gatk", "fastqc", "bwa", "bcftools", "tabix", "perl"):
        path = binaries / name
        path.write_text(MOCK)
        path.chmod(0o755)
    env = dict(os.environ, PATH=f"{binaries}:{os.environ['PATH']}",
               MOCK_LOG=str(log), MOCK_CONTIG=contig)
    stages = sorted((root / "scripts_").glob("[0-9][0-9]_*.sh"))
    assert len(stages) == 14
    for stage in stages:
        subprocess.run(["bash", str(stage)], cwd=tmp, env=env, check=True)
    prefix = work / "variants" / f"{sample}.{contig}"
    assert Path(f"{prefix}.annotated.hg38_multianno.txt").is_file()
    assert Path(f"{prefix}.filtered.vcf.gz").is_file()
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    alignment = next(c for c in calls if c[:2] == ["bwa", "mem"])
    group = alignment[alignment.index("-R") + 1]
    assert f"\\tSM:{sample}\\t" in group
    filters = [c for c in calls if c[:2] == ["gatk", "VariantFiltration"]]
    expressions = [[c[i+1] for i, a in enumerate(c[:-1]) if a == "--filter-expression"]
                   for c in filters]
    assert expressions == [
        ["QD < 2.0", "FS > 60.0", "SOR > 3.0", "MQ < 40.0",
         "MQRankSum < -12.5", "ReadPosRankSum < -8.0"],
        ["QD < 2.0", "FS > 200.0", "ReadPosRankSum < -20.0"],
    ]
    caller = next(c for c in calls if c[:2] == ["gatk", "HaplotypeCaller"])
    assert caller[caller.index("-L") + 1] == contig
    annotation = next(c for c in calls if c[0] == "perl" and "-protocol" in c)
    assert annotation[annotation.index("-protocol") + 1] == (
        "refGene,avsnp150,gnomad211_genome,clinvar_20221231,cosmic70,dbnsfp42a")
    assert any(c[:2] == ["gatk", "AnalyzeCovariates"] for c in calls) == bool(plots)
    print(f"PASS: all 14 stages, file handoffs, read group, filters and annotation ({sample}, {contig})")
    # Missing reads fail before invoking FastQC.
    (reads / f"{sample}_1.fastq").unlink()
    result = subprocess.run(["bash", str(stages[3])], cwd=tmp, env=env,
                            capture_output=True, text=True)
    assert result.returncode != 0 and "Missing or empty file" in result.stderr
    print("PASS: missing-read check")

if __name__ == "__main__":
    for contig, sample, plots in (("chr17", "Example", 0), ("chr2", "Synthetic", 1)):
        with tempfile.TemporaryDirectory() as folder:
            run_example(Path(folder), contig, sample, plots)
    print("All mocked workflow checks passed; no real bioinformatics programs were run.")
