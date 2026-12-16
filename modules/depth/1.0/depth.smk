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
def _depth_args(o, overlap_once):
    a = ["-a", f"-Q {o['min_mapq']}", f"-q {o['min_baseq']}"]
    a += [f"-g {o['include_flags']}"] if o.get("include_flags") else []
    a += [f"-G {o['exclude_flags']}"] if o.get("exclude_flags") else []
    a += ["-s"] if overlap_once else []
    return " ".join(a)

READ_ARGS = _depth_args(_O["read_depth"], overlap_once = False)
FRAG_ARGS = _depth_args(_O["fragment_depth"], overlap_once = True)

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

# Everything that changes output bytes. A region_set name on disk keeps one fingerprint.
SETTINGS = {
    "module": "depth-1.0",
    "read_depth": READ_ARGS,
    "fragment_depth": FRAG_ARGS,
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


# Per-base read depth (mates counted separately) and fragment depth (a pair's overlap counted once) over
# the region bed: bgzipped, tabix-indexed chrom, pos, read_depth, fragment_depth, plus a provenance file.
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
        read_args = READ_ARGS,
        frag_args = FRAG_ARGS,
        expected = lambda w: EXPECTED[_rb(w.genome_build)],
        regions = lambda w: json.dumps(REGION_DEF[_rb(w.genome_build)]),
        source = CFG["inputs"]["sample_bam"],
        region_set = REGION_SET,
        fingerprint = FINGERPRINT,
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
        test -s {params.fasta}.fai
        samtools depth {params.read_args} -b {input.bed} --reference {params.fasta} {input.bam} > {params.tmp}.read 2> {log}
        samtools depth {params.frag_args} -b {input.bed} --reference {params.fasta} {input.bam} > {params.tmp}.frag 2>> {log}
        n=$(wc -l < {params.tmp}.read); m=$(wc -l < {params.tmp}.frag)
        if [ "$n" -ne {params.expected} ] || [ "$m" -ne {params.expected} ]; then
            echo "{wildcards.sample_id}: $n read / $m fragment rows, expected {params.expected}" >> {log}
            rm -f {params.tmp}.read {params.tmp}.frag; exit 1
        fi
        paste {params.tmp}.read {params.tmp}.frag | awk -F'\t' -v OFS='\t' '
            $1 != $4 || $2 != $5 {{ print "position mismatch at row " NR > "/dev/stderr"; exit 1 }}
            {{ print $1, $2, $3, $6 }}' 2>> {log} | bgzip > {output.depth}.partial
        rm -f {params.tmp}.read {params.tmp}.frag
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
            echo "columns	chrom pos read_depth fragment_depth"
            echo "read_depth	samtools depth {params.read_args} -b <bed> --reference <reference>"
            echo "fragment_depth	samtools depth {params.frag_args} -b <bed> --reference <reference>"
            echo "regions	{params.regions}"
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
            f.write("read_depth: " + json.dumps(f"samtools depth {READ_ARGS} -b <bed> --reference <reference>") + "\n")
            f.write("fragment_depth: " + json.dumps(f"samtools depth {FRAG_ARGS} -b <bed> --reference <reference>") + "\n")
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
