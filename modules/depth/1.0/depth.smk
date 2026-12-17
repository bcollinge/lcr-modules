#!/usr/bin/env snakemake


##### ATTRIBUTION #####


# Original Author:  Brett Collinge
# Module Author:    Brett Collinge
# Contributors:     N/A


##### SETUP #####

import hashlib
import json
import os

import oncopipe as op

# `CFG` is a shortcut to `config["lcr-modules"]["depth"]`
CFG = op.setup_module(
    name = "depth",
    version = "1.0",
    subdirectories = ["inputs", "depth", "outputs"],
)

localrules:
    _depth_input_bam,
    _depth_params,
    _depth_output,
    _depth_all


##### OPTIONS, REGIONS, REGION SET #####

_O = CFG["options"]
_R = CFG["resources"]["depth"]

# samtools depth always skips UNMAP, SECONDARY, QCFAIL and DUP reads; -g puts listed flags back, and -G
# does not lift those defaults.
def _depth_args(c):
    a = ["-a", f"-Q {c['min_mapq']}", f"-q {c['min_baseq']}"]
    a += [f"-g {c['include_flags']}"] if c.get("include_flags") else []
    a += [f"-G {c['exclude_flags']}"] if c.get("exclude_flags") else []
    a += ["-s"] if c.get("overlap_once") else []
    return " ".join(a)

COLUMNS = list(_O["columns"])
assert COLUMNS, "depth: options.columns is empty"
assert all(n.replace("_", "").isalnum() for n in COLUMNS), "depth: column names are letters, digits and '_'"
ARGS = {n: _depth_args(c) for n, c in _O["columns"].items()}
assert _O["read_mode"] in ("regions", "stream"), "depth: options.read_mode is 'regions' or 'stream'"

REGION_SET = CFG["region_set"]
assert REGION_SET and REGION_SET != "__UPDATE__", "depth: set region_set"
assert "/" not in REGION_SET, "depth: region_set may not contain '/'"

_RB = {}
if "region_build" in CFG["samples"].columns:
    _RB = dict(zip(CFG["samples"].genome_build, CFG["samples"].region_build.fillna(CFG["samples"].genome_build)))
def _rb(genome_build):
    return _RB.get(genome_build, genome_build)

for _b in set(map(_rb, CFG["samples"].genome_build)):
    assert CFG["regions_bed"].get(_b), f"depth: no regions_bed for region build {_b}"

def _bed_bp(path):
    with open(path) as f:
        return sum(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in f if l.strip() and not l.startswith("#"))

def _md5_file(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()

_BEDS = dict(CFG["regions_bed"])
EXPECTED = {b: _bed_bp(p) for b, p in _BEDS.items()}
REGION_DEF = {b: {"bed": p, "md5": _md5_file(p), "bp": EXPECTED[b]} for b, p in _BEDS.items()}

# Everything that changes output bytes. read_mode does not: both modes count the same reads.
# A region_set name on disk keeps one fingerprint.
SETTINGS = {
    "module": "depth-1.0",
    "columns": [[n, ARGS[n]] for n in COLUMNS],
    "regions": REGION_DEF,
    "samtools_env_md5": _md5_file(CFG["conda_envs"]["samtools"]),
}
FINGERPRINT = hashlib.md5(json.dumps(SETTINGS, sort_keys = True).encode()).hexdigest()[:16]

for _st, _gb in CFG["samples"][["seq_type", "genome_build"]].drop_duplicates().itertuples(index = False):
    _p = CFG["dirs"]["outputs"] + f"{_st}--{_gb}/{REGION_SET}/params.yaml"
    if os.path.exists(_p):
        _fp = [l.split(":", 1)[1].strip() for l in open(_p) if l.startswith("fingerprint:")]
        assert _fp and _fp[0] == FINGERPRINT, (
            f"depth: {_p} has fingerprint {_fp[0] if _fp else 'none'}, this run's settings give {FINGERPRINT}. "
            "A region_set name keeps one set of settings: choose a new name or remove the old outputs.")

# One samtools depth pass per column, each to its own file; the files are then pasted into one table.
_PASSES = "\n".join(
    f'samtools depth {ARGS[n]} -b {{input.bed}} --reference {{params.fasta}} "$src" > {{params.tmp}}.{n} 2>> {{log}}'
    for n in COLUMNS)
_TMPS = " ".join(f"{{params.tmp}}.{n}" for n in COLUMNS)
_CUTS = " ".join(f"<(cut -f3 {{params.tmp}}.{n})" for n in COLUMNS[1:])
_HEADER_COLS = "\n".join(
    f'            echo "{n}	samtools depth {ARGS[n]} -b <bed> --reference <reference>"' for n in COLUMNS).lstrip()


##### RULES #####


# Symlinks the input files into the module results directory (under '00-inputs/'); the index is
# linked under both .bai and .crai names so htslib finds it for BAM or CRAM content.
rule _depth_input_bam:
    params:
        bam = CFG["inputs"]["sample_bam"],
        bai = CFG["inputs"]["sample_bai"]
    output:
        bam = CFG["dirs"]["inputs"] + "bam/{seq_type}--{genome_build}/{sample_id}.bam",
        bai = CFG["dirs"]["inputs"] + "bam/{seq_type}--{genome_build}/{sample_id}.bam.bai",
        crai = CFG["dirs"]["inputs"] + "bam/{seq_type}--{genome_build}/{sample_id}.bam.crai"
    run:
        for f in (params.bam, params.bai):
            assert os.path.exists(f), f"missing input {f}"
        op.absolute_symlink(params.bam, output.bam)
        op.absolute_symlink(params.bai, output.bai)
        op.absolute_symlink(params.bai, output.crai)


# Per-base depth over the region bed, one column per configured definition: bgzipped, tabix-indexed
# chrom, pos, <columns>, plus a provenance file. With read_mode 'regions' the reads overlapping the bed are
# first extracted through the index (each read once), so the passes read only those; 'stream' reads the
# whole alignment in every pass. Memory is capped at the job's mem_mb (ulimit -v).
rule _depth_depth:
    input:
        bam = str(rules._depth_input_bam.output.bam),
        bai = str(rules._depth_input_bam.output.bai),
        crai = str(rules._depth_input_bam.output.crai),
        bed = lambda w: _BEDS[_rb(w.genome_build)]
    output:
        depth = CFG["dirs"]["depth"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.depth.tsv.gz",
        tbi = CFG["dirs"]["depth"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.depth.tsv.gz.tbi",
        header = CFG["dirs"]["depth"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.header.txt"
    log:
        CFG["logs"]["depth"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.log"
    benchmark:
        CFG["dirs"]["depth"] + "benchmarks/{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.tsv"
    params:
        fasta = CFG["reference"]["fasta"],
        expected = lambda w: EXPECTED[_rb(w.genome_build)],
        regions = lambda w: json.dumps(REGION_DEF[_rb(w.genome_build)]),
        source = CFG["inputs"]["sample_bam"],
        region_set = REGION_SET,
        fingerprint = FINGERPRINT,
        read_mode = _O["read_mode"],
        columns = " ".join(COLUMNS),
        tmp = CFG["dirs"]["depth"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.tmp"
    conda:
        CFG["conda_envs"]["samtools"]
    threads:
        CFG["threads"]["depth"]
    resources:
        mem_mb = lambda w, attempt: _R["mem_mb"] * attempt,
        runtime = lambda w, attempt: _R["runtime"] * attempt,
        cram_readers = _R["cram_readers"]
    shell:
        r"""
        set -euo pipefail
        ulimit -v $(( {resources.mem_mb} * 1024 ))
        test -s {params.fasta}.fai
        : > {log}
        rm -f {params.tmp}.*
        src={input.bam}
        if [ "{params.read_mode}" = regions ]; then
            samtools view -M -L {input.bed} -b -1 -o {params.tmp}.bam --reference {params.fasta} {input.bam} 2>> {log}
            src={params.tmp}.bam
        fi
        """ + _PASSES + r"""
        for f in """ + _TMPS + r"""; do
            n=$(wc -l < $f)
            if [ "$n" -ne {params.expected} ]; then
                echo "{wildcards.sample_id}: $f has $n rows, expected {params.expected}" >> {log}
                rm -f {params.tmp}.*; exit 1
            fi
        done
        """ + (f"paste {{params.tmp}}.{COLUMNS[0]} " + _CUTS if len(COLUMNS) > 1 else f"cat {{params.tmp}}.{COLUMNS[0]}") + r""" \
            | bgzip > {output.depth}.partial
        """ + "".join(
            f'cmp -s <(cut -f1,2 {{params.tmp}}.{COLUMNS[0]}) <(cut -f1,2 {{params.tmp}}.{n}) '
            f'|| {{{{ echo "positions differ between {COLUMNS[0]} and {n}" >> {{log}}; rm -f {{params.tmp}}.* {{output.depth}}.partial; exit 1; }}}}\n        '
            for n in COLUMNS[1:]) + r"""
        n=$(wc -l < {params.tmp}.""" + COLUMNS[0] + r""")
        rm -f {params.tmp}.*
        mv {output.depth}.partial {output.depth}
        tabix -s 1 -b 2 -e 2 {output.depth} 2>> {log}
        {{
            echo "sample_id	{wildcards.sample_id}"
            echo "seq_type	{wildcards.seq_type}"
            echo "genome_build	{wildcards.genome_build}"
            echo "module	depth-1.0"
            echo "region_set	{params.region_set}"
            echo "fingerprint	{params.fingerprint}"
            echo "source	{params.source}"
            echo "source_realpath	$(readlink -f {input.bam})"
            echo "reference	{params.fasta}"
            echo "samtools	$(samtools --version | head -1)"
            echo "htslib	$(samtools --version | sed -n 2p)"
            echo "read_mode	{params.read_mode}"
            echo "columns	chrom pos {params.columns}"
            """ + _HEADER_COLS + r"""
            printf 'regions\t%s\n' '{params.regions}'
            echo "rows	$n"
        }} > {output.header}
        """


# The region set's resolved settings and fingerprint, beside its outputs.
rule _depth_params:
    output:
        CFG["dirs"]["outputs"] + "{seq_type}--{genome_build}/" + REGION_SET + "/params.yaml"
    run:
        with open(output[0], "w") as f:
            f.write(f"region_set: {REGION_SET}\nfingerprint: {FINGERPRINT}\n")
            f.write("columns: " + json.dumps(["chrom", "pos"] + COLUMNS) + "\n")
            for n in COLUMNS:
                f.write(f"{n}: " + json.dumps(f"samtools depth {ARGS[n]} -b <bed> --reference <reference>") + "\n")
            f.write("settings: " + json.dumps(SETTINGS, sort_keys = True) + "\n")


# Symlinks the final outputs into '99-outputs/'.
rule _depth_output:
    input:
        depth = str(rules._depth_depth.output.depth),
        tbi = str(rules._depth_depth.output.tbi),
        header = str(rules._depth_depth.output.header),
        params = str(rules._depth_params.output)
    output:
        depth = CFG["dirs"]["outputs"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.depth.tsv.gz",
        tbi = CFG["dirs"]["outputs"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.depth.tsv.gz.tbi",
        header = CFG["dirs"]["outputs"] + "{seq_type}--{genome_build}/" + REGION_SET + "/{sample_id}.header.txt"
    run:
        for k in ("depth", "tbi", "header"):
            op.relative_symlink(input[k], output[k], in_module = True)


rule _depth_all:
    input:
        expand(
            [str(rules._depth_output.output.depth), str(rules._depth_output.output.header)],
            zip,
            seq_type = CFG["samples"]["seq_type"],
            genome_build = CFG["samples"]["genome_build"],
            sample_id = CFG["samples"]["sample_id"])


##### CLEANUP #####

op.cleanup_module(CFG)
