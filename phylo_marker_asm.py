#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from __future__ import annotations

import argparse
import collections
import datetime as dt
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

from rich import box
from rich.console import Console
from rich.panel import Panel
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    SpinnerColumn,
    TextColumn,
    TimeElapsedColumn,
)
from rich.table import Table
from rich_argparse import RawDescriptionRichHelpFormatter


VERSION = "0.2.0"

INPUT_HELP = """
[bold cyan]Input file requirements[/bold cyan]

1. Target-enriched paired-end reads
   - Use -1/--read1 for R1 FASTQ and -2/--read2 for R2 FASTQ.
   - The input reads should already be extracted or enriched for the target locus, for example ITS-related reads from metagenomic data.
   - .fastq/.fq and gzip-compressed .gz files are supported.
   - FASTQ records must use the standard 4-line format. The first whitespace-delimited field is used as the read name.
   - R1 and R2 should use matching read ids. Trailing /1 and /2 are normalized automatically.

2. External tools
   - fastp: Q20 filtering, paired-read retention, and merged-read output.
   - minimap2/minimap: all-vs-all overlap detection across all retained and merged reads.
   - miniasm: assembly from the filtered overlap PAF.

3. Output interpretation
   - <prefix>.contigs.fasta: assembled contig sequences.
   - <prefix>.summary.tsv: read, overlap, contig, and graph summary.
   - <prefix>.multipath.graphs.gfa/.dot: written only when the assembly graph has multipath, branching, or multi-contig structure.
   - <prefix>.log and <prefix>.state.jsonl: logs, elapsed time, commands, and resume state.
"""

DEFAULT_HELP = """
[bold cyan]Default parameter details[/bold cyan]

fastp quality control
  --qphred 20
      Q20 is the qualified-base threshold passed to fastp --qualified_quality_phred.
  --max-lowq-percent 40
      Maximum percentage of bases below Q20 allowed per read, passed to fastp --unqualified_percent_limit.
  --min-read-length 50
      Minimum read length retained after fastp filtering.
  --fastp-compression 6
      gzip compression level for fastp outputs.

read preparation
  clean R1, clean R2, and merged reads are converted to one combined FASTA before overlap detection.

overlap and assembly
  --ava-preset ava-pb
      minimap2 preset for all-vs-all overlap detection across all combined reads.
  --overlap-identity 1.0
      Overlap PAF identity filter. 1.0 means matches must equal block_length, i.e. 100% identity.
  --overlap-length 200
      Overlap PAF length filter. block_length must be >= 200 bp.
  --miniasm-min-coverage 1
      miniasm -c. Target-enriched read sets can be sparse, so the default is lowered to 1.
  --min-reads-to-assemble 2
      Fewer than 2 combined read records skip all-vs-all overlap and miniasm.

performance and resume behavior
  --threads defaults to all available CPU cores.
  Without --force, the pipeline reads .state.jsonl and _work/*.ok, checks the parameter hash and output files, then skips completed steps.
"""


def terminal_log_width() -> int:
    return max(40, shutil.get_terminal_size((120, 20)).columns // 2)


def now_iso() -> str:
    return dt.datetime.now().isoformat(timespec="seconds")


def strip_rich_markup(message: str) -> str:
    return re.sub(r"\[/?[A-Za-z][^\]]*\]", "", message)


def format_seconds(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.1f}s"
    minutes, sec = divmod(seconds, 60)
    if minutes < 60:
        return f"{int(minutes)}m{sec:04.1f}s"
    hours, minutes = divmod(minutes, 60)
    return f"{int(hours)}h{int(minutes):02d}m{sec:04.1f}s"


def human_int(value: int) -> str:
    return f"{value:,}"


def n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    total = sum(lengths)
    half = total / 2
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running >= half:
            return length
    return 0


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be > 0")
    return parsed


def nonnegative_int(value: str) -> int:
    parsed = int(value)
    if parsed < 0:
        raise argparse.ArgumentTypeError("must be >= 0")
    return parsed


def fraction(value: str) -> float:
    parsed = float(value)
    if parsed < 0 or parsed > 1:
        raise argparse.ArgumentTypeError("must be between 0 and 1")
    return parsed


class ShowRichText(argparse.Action):
    def __init__(self, option_strings, dest=argparse.SUPPRESS, default=argparse.SUPPRESS, **kwargs):
        self.text = kwargs.pop("text")
        super().__init__(
            option_strings=option_strings,
            dest=dest,
            nargs=0,
            default=default,
            **kwargs,
        )

    def __call__(self, parser, namespace, values, option_string=None):
        console = Console(width=terminal_log_width())
        console.print(Panel(self.text.strip(), border_style="cyan", expand=False))
        parser.exit()


class RichRunLogger:
    def __init__(self, log_path: Path, quiet: bool = False):
        self.log_path = log_path
        self.quiet = quiet
        self.log_path.parent.mkdir(parents=True, exist_ok=True)

    def _console(self) -> Console:
        return Console(width=terminal_log_width(), highlight=False)

    def log(self, level: str, message: str, style: str = "white", plain: str | None = None):
        ts = now_iso()
        if not self.quiet:
            self._console().print(f"[dim]{ts}[/dim] [{style}]{level:<5}[/] {message}")
        plain_message = strip_rich_markup(plain if plain is not None else message)
        with self.log_path.open("a", encoding="utf-8") as handle:
            handle.write(f"{ts}\t{level}\t{plain_message}\n")

    def info(self, message: str, plain: str | None = None):
        self.log("INFO", message, "cyan", plain)

    def warn(self, message: str, plain: str | None = None):
        self.log("WARN", message, "yellow", plain)

    def error(self, message: str, plain: str | None = None):
        self.log("ERROR", message, "red", plain)

    def success(self, message: str, plain: str | None = None):
        self.log("DONE", message, "green", plain)

    def command(self, cmd: list[str], plain_prefix: str = "command"):
        rendered = shlex.join([str(item) for item in cmd])
        self.info(f"[bold magenta]{plain_prefix}[/]: [white]{rendered}[/]", f"{plain_prefix}: {rendered}")

    def params(self, args: argparse.Namespace, paths: "PipelinePaths", params_hash: str):
        if self.quiet:
            return
        table = Table(title="phylo_marker_asm parameters", box=box.SIMPLE_HEAVY, show_lines=False)
        table.add_column("parameter", style="bold cyan")
        table.add_column("value", style="green")
        rows = [
            ("read1", str(args.read1)),
            ("read2", str(args.read2)),
            ("outdir", str(paths.outdir)),
            ("prefix", paths.prefix),
            ("threads", str(args.threads)),
            ("qphred", str(args.qphred)),
            ("max_lowq_percent", str(args.max_lowq_percent)),
            ("overlap_identity", str(args.overlap_identity)),
            ("overlap_length", str(args.overlap_length)),
            ("params_hash", params_hash),
        ]
        for key, value in rows:
            table.add_row(key, value)
        self._console().print(table)


@dataclass(frozen=True)
class PipelinePaths:
    outdir: Path
    workdir: Path
    prefix: str
    run_log: Path
    state_log: Path
    external_log: Path
    clean_r1: Path
    clean_r2: Path
    merged: Path
    fastp_json: Path
    fastp_html: Path
    combined_reads: Path
    overlap_paf: Path
    filtered_paf: Path
    assembly_gfa: Path
    summary: Path
    contigs: Path
    multipath_gfa: Path
    multipath_dot: Path


class Checkpoints:
    def __init__(self, workdir: Path, state_log: Path, params_hash: str, force: bool, logger: RichRunLogger):
        self.workdir = workdir
        self.state_log = state_log
        self.params_hash = params_hash
        self.force = force
        self.logger = logger
        self._state_done: set[str] | None = None

    def ok_path(self, step: str) -> Path:
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", step).strip("._-")
        return self.workdir / f"{safe}.ok"

    def done(self, step: str, outputs: list[Path] | tuple[Path, ...] = ()) -> bool:
        if self.force:
            return False
        if not self._state_has_done(step):
            return False
        ok_path = self.ok_path(step)
        if not ok_path.exists():
            return False
        with ok_path.open(encoding="utf-8") as handle:
            data = json.load(handle)
        if data.get("status") != "done":
            return False
        if data.get("params_hash") != self.params_hash:
            self.logger.warn(
                f"[yellow]{step}[/] checkpoint parameter hash mismatch; rerunning",
                f"{step} checkpoint hash mismatch; rerun",
            )
            return False
        missing = [path for path in outputs if not path.exists()]
        if missing:
            self.logger.warn(
                f"[yellow]{step}[/] checkpoint exists but outputs are missing; rerunning: {', '.join(str(p) for p in missing)}",
                f"{step} checkpoint exists but outputs are missing",
            )
            return False
        return True

    def _state_has_done(self, step: str) -> bool:
        if self._state_done is None:
            done_steps: set[str] = set()
            if self.state_log.exists():
                with self.state_log.open(encoding="utf-8") as handle:
                    for line in handle:
                        if not line.strip():
                            continue
                        data = json.loads(line)
                        if data.get("status") == "done" and data.get("params_hash") == self.params_hash:
                            done_steps.add(str(data.get("step")))
            self._state_done = done_steps
        return step in self._state_done

    def mark_done(self, step: str, outputs: list[Path] | tuple[Path, ...], elapsed: float, meta: dict):
        payload = {
            "time": now_iso(),
            "step": step,
            "status": "done",
            "params_hash": self.params_hash,
            "elapsed_sec": round(elapsed, 3),
            "outputs": [str(path) for path in outputs],
            "meta": meta,
        }
        ok_path = self.ok_path(step)
        ok_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        with self.state_log.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(payload, ensure_ascii=False) + "\n")
        if self._state_done is not None:
            self._state_done.add(step)


def build_parser() -> argparse.ArgumentParser:
    default_threads = max(1, os.cpu_count() or 1)
    parser = argparse.ArgumentParser(
        prog="phylo-marker-asm",
        formatter_class=RawDescriptionRichHelpFormatter,
        description="""
Compact target-read assembly pipeline:
  fastp Q20 paired-read filtering + merging
  minimap2 all-vs-all overlap across all retained and merged reads
  miniasm assembly with exact-overlap PAF filtering
""",
        epilog="""
Examples:
  phylo-marker-asm -1 sample_R1.fq.gz -2 sample_R2.fq.gz -o asm_out -p sample -t 32

More help:
  phylo-marker-asm --help_input
  phylo-marker-asm --help_default
""",
    )

    required = parser.add_argument_group("required arguments")
    required.add_argument("-1", "--read1", required=True, type=Path, help="R1 FASTQ(.gz)")
    required.add_argument("-2", "--read2", required=True, type=Path, help="R2 FASTQ(.gz)")
    required.add_argument("-o", "--outdir", required=True, type=Path, help="Output directory")

    optional = parser.add_argument_group("optional arguments")
    optional.add_argument("-p", "--prefix", default=None, help="Output prefix; default: inferred from R1 file name")
    optional.add_argument("-t", "--threads", type=positive_int, default=default_threads, help=f"CPU threads; default: {default_threads}")
    optional.add_argument("--fastp", default="fastp", help="fastp executable path; default: fastp")
    optional.add_argument("--minimap", default="minimap2", help="minimap/minimap2 executable path; default: minimap2")
    optional.add_argument("--miniasm", default="miniasm", help="miniasm executable path; default: miniasm")
    optional.add_argument("--qphred", type=positive_int, default=20, help="fastp qualified-base Q threshold; default: 20")
    optional.add_argument(
        "--max-lowq-percent",
        type=nonnegative_int,
        default=40,
        help="Maximum percentage of bases below --qphred allowed per read; default: 40",
    )
    optional.add_argument("--min-read-length", type=positive_int, default=50, help="Minimum read length retained by fastp; default: 50")
    optional.add_argument("--fastp-compression", type=positive_int, default=6, help="fastp gzip compression level; default: 6")
    optional.add_argument("--ava-preset", default="ava-pb", help="All-vs-all minimap preset; default: ava-pb")
    optional.add_argument("--overlap-identity", type=fraction, default=1.0, help="Minimum overlap PAF identity; default: 1.0")
    optional.add_argument("--overlap-length", type=positive_int, default=200, help="Minimum overlap PAF block length; default: 200")
    optional.add_argument("--miniasm-min-coverage", type=positive_int, default=1, help="miniasm -c; default: 1")
    optional.add_argument("--min-reads-to-assemble", type=positive_int, default=2, help="Minimum combined read records required to run assembly; default: 2")
    optional.add_argument("--force", action="store_true", help="Ignore checkpoints and rerun all steps; default: false")
    optional.add_argument("--quiet", action="store_true", help="Reduce terminal output while still writing logs; default: false")
    optional.add_argument("--help_input", action=ShowRichText, text=INPUT_HELP, help="Show detailed input file requirements")
    optional.add_argument(
        "--help_default",
        "--help-default",
        action=ShowRichText,
        text=DEFAULT_HELP,
        help="Show detailed default parameter explanations",
    )
    optional.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    return parser


def infer_prefix(read1: Path) -> str:
    name = read1.name
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq", ".gz"):
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
            break
    name = re.sub(r"([._-])R?1([._-]?001)?$", "", name, flags=re.IGNORECASE)
    return sanitize_token(name) or "phylo_marker_asm"


def sanitize_token(value: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._-")
    return cleaned or "item"


def prepare_paths(args: argparse.Namespace) -> PipelinePaths:
    prefix = sanitize_token(args.prefix) if args.prefix else infer_prefix(args.read1)
    outdir = args.outdir
    workdir = outdir / "_work"
    return PipelinePaths(
        outdir=outdir,
        workdir=workdir,
        prefix=prefix,
        run_log=outdir / f"{prefix}.log",
        state_log=outdir / f"{prefix}.state.jsonl",
        external_log=outdir / f"{prefix}.external.stderr.log",
        clean_r1=outdir / f"{prefix}.q20.R1.fastq.gz",
        clean_r2=outdir / f"{prefix}.q20.R2.fastq.gz",
        merged=outdir / f"{prefix}.merged.fastq.gz",
        fastp_json=outdir / f"{prefix}.fastp.json",
        fastp_html=outdir / f"{prefix}.fastp.html",
        combined_reads=workdir / f"{prefix}.combined_reads.fasta",
        overlap_paf=workdir / f"{prefix}.ava.paf",
        filtered_paf=workdir / f"{prefix}.ovl.filtered.paf",
        assembly_gfa=workdir / f"{prefix}.gfa",
        summary=outdir / f"{prefix}.summary.tsv",
        contigs=outdir / f"{prefix}.contigs.fasta",
        multipath_gfa=outdir / f"{prefix}.multipath.graphs.gfa",
        multipath_dot=outdir / f"{prefix}.multipath.graphs.dot",
    )


def ensure_inputs(args: argparse.Namespace):
    for path in (args.read1, args.read2):
        if not path.exists():
            raise SystemExit(f"Input file does not exist: {path}")
        if not path.is_file():
            raise SystemExit(f"Input path is not a file: {path}")


def ensure_tools(args: argparse.Namespace, logger: RichRunLogger):
    missing = []
    for label, tool in (("fastp", args.fastp), ("minimap", args.minimap), ("miniasm", args.miniasm)):
        if shutil.which(tool) is None:
            missing.append(f"{label}={tool}")
    if missing:
        logger.error(f"Missing required external tools: [bold red]{', '.join(missing)}[/]")
        raise SystemExit("Missing required external tools: " + ", ".join(missing))


def file_fingerprint(path: Path) -> dict:
    stat = path.stat()
    return {
        "path": str(path.resolve()),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def params_hash(args: argparse.Namespace) -> str:
    payload = {
        "version": VERSION,
        "read1": file_fingerprint(args.read1),
        "read2": file_fingerprint(args.read2),
        "fastp": args.fastp,
        "minimap": args.minimap,
        "miniasm": args.miniasm,
        "qphred": args.qphred,
        "max_lowq_percent": args.max_lowq_percent,
        "min_read_length": args.min_read_length,
        "fastp_compression": args.fastp_compression,
        "ava_preset": args.ava_preset,
        "overlap_identity": args.overlap_identity,
        "overlap_length": args.overlap_length,
        "miniasm_min_coverage": args.miniasm_min_coverage,
        "min_reads_to_assemble": args.min_reads_to_assemble,
    }
    text = json.dumps(payload, sort_keys=True, ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def open_text_auto(path: Path):
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def iter_fastq(path: Path):
    with open_text_auto(path) as handle:
        while True:
            name = handle.readline()
            if not name:
                break
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not quality:
                raise ValueError(f"Malformed FASTQ record near {name.strip()} in {path}")
            if not name.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record near {name.strip()} in {path}")
            yield name[1:].strip().split()[0], sequence.strip()


def normalize_read_id(name: str) -> str:
    token = name.strip().split()[0]
    if token.endswith("/1") or token.endswith("/2"):
        return token[:-2]
    return token


def fasta_header_name(source: str, index: int, read_name: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.:/#-]+", "_", read_name).strip("_")
    return f"{source}_{index}_{safe}"


def run_command(cmd: list[str], stdout_path: Path | None, stderr_path: Path, logger: RichRunLogger) -> float:
    logger.command(cmd)
    start = time.perf_counter()
    stderr_path.parent.mkdir(parents=True, exist_ok=True)
    with stderr_path.open("ab") as err:
        err.write(f"\n## {now_iso()} CMD {shlex.join([str(item) for item in cmd])}\n".encode("utf-8"))
        if stdout_path is None:
            completed = subprocess.run(cmd, stdout=err, stderr=err, check=False)
        else:
            stdout_path.parent.mkdir(parents=True, exist_ok=True)
            with stdout_path.open("wb") as out:
                completed = subprocess.run(cmd, stdout=out, stderr=err, check=False)
    elapsed = time.perf_counter() - start
    if completed.returncode != 0:
        logger.error(
            f"Command failed with exit code [bold red]{completed.returncode}[/]; see {stderr_path}",
            f"command failed with exit code {completed.returncode}; see {stderr_path}",
        )
        raise SystemExit(completed.returncode)
    logger.success(f"Command completed in [green]{format_seconds(elapsed)}[/]")
    return elapsed


def run_fastp(args: argparse.Namespace, paths: PipelinePaths, checkpoints: Checkpoints, logger: RichRunLogger) -> float:
    outputs = [paths.clean_r1, paths.clean_r2, paths.merged, paths.fastp_json, paths.fastp_html]
    if checkpoints.done("fastp", outputs):
        logger.success("[green]fastp[/] already completed; skipping")
        return 0.0
    cmd = [
        args.fastp,
        "-i",
        str(args.read1),
        "-I",
        str(args.read2),
        "-o",
        str(paths.clean_r1),
        "-O",
        str(paths.clean_r2),
        "--qualified_quality_phred",
        str(args.qphred),
        "--unqualified_percent_limit",
        str(args.max_lowq_percent),
        "--length_required",
        str(args.min_read_length),
        "--thread",
        str(args.threads),
        "--compression",
        str(args.fastp_compression),
        "--detect_adapter_for_pe",
        "--merge",
        "--merged_out",
        str(paths.merged),
        "--html",
        str(paths.fastp_html),
        "--json",
        str(paths.fastp_json),
    ]
    elapsed = run_command(cmd, None, paths.external_log, logger)
    checkpoints.mark_done("fastp", outputs, elapsed, {"tool": "fastp"})
    return elapsed


def count_fasta_records(path: Path) -> tuple[int, int]:
    records = 0
    bases = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                records += 1
            else:
                bases += len(line.strip())
    return records, bases


def write_fasta_record(handle, name: str, sequence: str):
    handle.write(f">{name}\n")
    for start in range(0, len(sequence), 100):
        handle.write(sequence[start : start + 100] + "\n")


def run_read_combining(
    args: argparse.Namespace,
    paths: PipelinePaths,
    checkpoints: Checkpoints,
    logger: RichRunLogger,
) -> dict[str, int]:
    outputs = [paths.combined_reads]
    if checkpoints.done("combine_reads", outputs):
        reads, bases = count_fasta_records(paths.combined_reads)
        logger.success("[green]combine_reads[/] already completed; skipping")
        return {"reads": reads, "bases": bases}

    start = time.perf_counter()
    reads = 0
    bases = 0
    sources = [
        ("R1", paths.clean_r1),
        ("R2", paths.clean_r2),
        ("M", paths.merged),
    ]
    with paths.combined_reads.open("w", encoding="utf-8") as output:
        for source, fastq_path in sources:
            if not fastq_path.exists():
                continue
            for index, (read_name, sequence) in enumerate(iter_fastq(fastq_path), start=1):
                output_name = fasta_header_name(source, index, read_name)
                write_fasta_record(output, output_name, sequence)
                reads += 1
                bases += len(sequence)
    elapsed = time.perf_counter() - start
    logger.info(
        f"Combined reads: [green]{human_int(reads)}[/] records, [green]{human_int(bases)}[/] bp",
        f"combined reads: {reads} records, {bases} bp",
    )
    checkpoints.mark_done("combine_reads", outputs, elapsed, {"reads": reads, "bases": bases})
    return {"reads": reads, "bases": bases}


def filter_overlap_paf(input_paf: Path, output_paf: Path, min_identity: float, min_length: int) -> tuple[int, int]:
    raw = 0
    kept = 0
    with input_paf.open(encoding="utf-8", errors="replace") as src, output_paf.open("w", encoding="utf-8") as dst:
        for line in src:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            qname = fields[0]
            tname = fields[5]
            if qname == tname:
                continue
            raw += 1
            matches = int(fields[9])
            block_len = int(fields[10])
            if block_len < min_length:
                continue
            identity = matches / block_len if block_len else 0
            if min_identity == 1.0:
                if matches != block_len:
                    continue
            elif identity < min_identity:
                continue
            dst.write(line)
            kept += 1
    return raw, kept


def parse_gfa(gfa_path: Path, contig_path: Path, assembly_name: str, safe_name: str) -> dict:
    segments: dict[str, int] = {}
    contig_lengths: list[int] = []
    links: list[tuple[str, str]] = []
    indegree: collections.Counter[str] = collections.Counter()
    outdegree: collections.Counter[str] = collections.Counter()

    with gfa_path.open(encoding="utf-8", errors="replace") as gfa, contig_path.open("w", encoding="utf-8") as contigs:
        for line in gfa:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S" and len(fields) >= 3:
                segment = fields[1]
                sequence = fields[2]
                length = len(sequence) if sequence != "*" else gfa_length_from_tags(fields[3:])
                segments[segment] = length
                if sequence != "*" and sequence:
                    contig_lengths.append(length)
                    header = f"{safe_name}|{segment}|assembly={safe_name}|len={length}"
                    contigs.write(f">{header}\n")
                    for start in range(0, len(sequence), 100):
                        contigs.write(sequence[start : start + 100] + "\n")
            elif fields[0] == "L" and len(fields) >= 5:
                source = fields[1]
                target = fields[3]
                links.append((source, target))
                outdegree[source] += 1
                indegree[target] += 1

    branch_nodes = sum(1 for node in set(indegree) | set(outdegree) if indegree[node] > 1 or outdegree[node] > 1)
    multipath = branch_nodes > 0 or (len(segments) > 1 and len(links) > 0) or len(contig_lengths) > 1
    return {
        "assembly": assembly_name,
        "safe_name": safe_name,
        "contigs": len(contig_lengths),
        "contig_bases": sum(contig_lengths),
        "contig_n50": n50(contig_lengths),
        "graph_segments": len(segments),
        "graph_links": len(links),
        "branch_nodes": branch_nodes,
        "multipath": multipath,
    }


def gfa_length_from_tags(tags: list[str]) -> int:
    for tag in tags:
        if tag.startswith("LN:i:"):
            return int(tag[5:])
    return 0


def write_direct_summary(summary_path: Path, stats: dict):
    with summary_path.open("w", encoding="utf-8") as handle:
        handle.write(
            "assembly\treads\tbases\traw_overlaps\tkept_overlaps\tcontigs\tcontig_bases\tcontig_n50\t"
            "graph_segments\tgraph_links\tbranch_nodes\tmultipath\tstatus\treason\telapsed_sec\n"
        )
        handle.write(
            f"{stats.get('assembly', '')}\t{stats.get('reads', 0)}\t{stats.get('bases', 0)}\t"
            f"{stats.get('raw_overlaps', 0)}\t{stats.get('kept_overlaps', 0)}\t{stats.get('contigs', 0)}\t"
            f"{stats.get('contig_bases', 0)}\t{stats.get('contig_n50', 0)}\t{stats.get('graph_segments', 0)}\t"
            f"{stats.get('graph_links', 0)}\t{stats.get('branch_nodes', 0)}\t{stats.get('multipath', False)}\t"
            f"{stats.get('status', '')}\t{stats.get('reason', '')}\t{stats.get('elapsed_sec', 0)}\n"
        )


def remove_if_exists(path: Path):
    if path.exists():
        path.unlink()


def write_direct_multipath_outputs(paths: PipelinePaths, stats: dict):
    remove_if_exists(paths.multipath_gfa)
    remove_if_exists(paths.multipath_dot)
    if not stats.get("multipath"):
        return
    safe_name = sanitize_token(paths.prefix)
    with paths.multipath_gfa.open("w", encoding="utf-8") as gfa_handle:
        append_prefixed_gfa(paths.assembly_gfa, gfa_handle, safe_name, paths.prefix)
    with paths.multipath_dot.open("w", encoding="utf-8") as dot_handle:
        dot_handle.write("digraph direct_read_assembly {\n  rankdir=LR;\n  node [shape=box, fontname=\"Helvetica\"];\n")
        append_dot_from_gfa(paths.assembly_gfa, dot_handle, safe_name, paths.prefix)
        dot_handle.write("}\n")


def run_direct_assembly(
    args: argparse.Namespace,
    paths: PipelinePaths,
    read_stats: dict[str, int],
    checkpoints: Checkpoints,
    logger: RichRunLogger,
) -> None:
    outputs = [paths.summary, paths.contigs]
    if checkpoints.done("assembly", outputs):
        logger.success("[green]assembly[/] already completed; skipping")
        return

    start = time.perf_counter()
    reads = read_stats.get("reads", 0)
    bases = read_stats.get("bases", 0)
    safe_name = sanitize_token(paths.prefix)
    remove_if_exists(paths.multipath_gfa)
    remove_if_exists(paths.multipath_dot)

    if reads < args.min_reads_to_assemble:
        paths.contigs.write_text("", encoding="utf-8")
        paths.assembly_gfa.write_text("", encoding="utf-8")
        stats = {
            "assembly": paths.prefix,
            "reads": reads,
            "bases": bases,
            "raw_overlaps": 0,
            "kept_overlaps": 0,
            "contigs": 0,
            "contig_bases": 0,
            "contig_n50": 0,
            "graph_segments": 0,
            "graph_links": 0,
            "branch_nodes": 0,
            "multipath": False,
            "status": "skipped",
            "reason": "too_few_reads",
            "elapsed_sec": 0.0,
        }
        write_direct_summary(paths.summary, stats)
        checkpoints.mark_done("assembly", outputs, 0.0, {"status": "skipped", "reason": "too_few_reads"})
        return

    overlap_cmd = [
        args.minimap,
        "-x",
        args.ava_preset,
        "-t",
        str(args.threads),
        str(paths.combined_reads),
        str(paths.combined_reads),
    ]
    run_command(overlap_cmd, paths.overlap_paf, paths.external_log, logger)
    raw_overlaps, kept_overlaps = filter_overlap_paf(
        paths.overlap_paf,
        paths.filtered_paf,
        args.overlap_identity,
        args.overlap_length,
    )

    if kept_overlaps == 0:
        paths.assembly_gfa.write_text("", encoding="utf-8")
        paths.contigs.write_text("", encoding="utf-8")
        stats = {
            "assembly": paths.prefix,
            "reads": reads,
            "bases": bases,
            "raw_overlaps": raw_overlaps,
            "kept_overlaps": kept_overlaps,
            "contigs": 0,
            "contig_bases": 0,
            "contig_n50": 0,
            "graph_segments": 0,
            "graph_links": 0,
            "branch_nodes": 0,
            "multipath": False,
            "status": "no_contig",
            "reason": "no_overlap_after_filter",
            "elapsed_sec": round(time.perf_counter() - start, 3),
        }
        write_direct_summary(paths.summary, stats)
        checkpoints.mark_done("assembly", outputs, stats["elapsed_sec"], {"status": "no_contig", "kept_overlaps": kept_overlaps})
        return

    assembly_cmd = [
        args.miniasm,
        "-f",
        str(paths.combined_reads),
        "-m",
        str(args.overlap_length),
        "-s",
        str(args.overlap_length),
        "-i",
        f"{args.overlap_identity:.6g}",
        "-c",
        str(args.miniasm_min_coverage),
        str(paths.filtered_paf),
    ]
    run_command(assembly_cmd, paths.assembly_gfa, paths.external_log, logger)
    graph_stats = parse_gfa(paths.assembly_gfa, paths.contigs, paths.prefix, safe_name)
    elapsed = time.perf_counter() - start
    status = "done" if graph_stats["contigs"] else "no_contig"
    reason = "ok" if graph_stats["contigs"] else "miniasm_no_sequence"
    stats = {
        "assembly": paths.prefix,
        "reads": reads,
        "bases": bases,
        "raw_overlaps": raw_overlaps,
        "kept_overlaps": kept_overlaps,
        **graph_stats,
        "status": status,
        "reason": reason,
        "elapsed_sec": round(elapsed, 3),
    }
    write_direct_summary(paths.summary, stats)
    write_direct_multipath_outputs(paths, stats)
    logger.info(
        f"Assembly output: [green]{human_int(stats['contigs'])}[/] contigs, "
        f"[green]{human_int(stats['contig_bases'])}[/] bp, multipath={stats['multipath']}",
        f"assembly output: {stats['contigs']} contigs, {stats['contig_bases']} bp, multipath={stats['multipath']}",
    )
    checkpoints.mark_done(
        "assembly",
        outputs,
        elapsed,
        {"status": status, "contigs": graph_stats["contigs"], "multipath": graph_stats["multipath"]},
    )


def dot_escape(value: str) -> str:
    return value.replace("\\", "\\\\").replace('"', '\\"')


def append_prefixed_gfa(source: Path, dest_handle, safe_name: str, assembly_name: str):
    dest_handle.write(f"# assembly={assembly_name}\n")
    with source.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S" and len(fields) >= 2:
                fields[1] = f"{safe_name}__{fields[1]}"
            elif fields[0] == "L" and len(fields) >= 4:
                fields[1] = f"{safe_name}__{fields[1]}"
                fields[3] = f"{safe_name}__{fields[3]}"
            elif fields[0] in {"a", "A"} and len(fields) >= 2:
                fields[1] = f"{safe_name}__{fields[1]}"
            dest_handle.write("\t".join(fields) + "\n")


def append_dot_from_gfa(source: Path, dest_handle, safe_name: str, assembly_name: str):
    dest_handle.write(f'  subgraph cluster_{safe_name} {{\n')
    dest_handle.write(f'    label="{dot_escape(assembly_name)}";\n')
    nodes: set[str] = set()
    edges: list[tuple[str, str]] = []
    lengths: dict[str, int] = {}
    with source.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields:
                continue
            if fields[0] == "S" and len(fields) >= 3:
                node = f"{safe_name}__{fields[1]}"
                nodes.add(node)
                lengths[node] = len(fields[2]) if fields[2] != "*" else gfa_length_from_tags(fields[3:])
            elif fields[0] == "L" and len(fields) >= 4:
                source_node = f"{safe_name}__{fields[1]}"
                target_node = f"{safe_name}__{fields[3]}"
                nodes.add(source_node)
                nodes.add(target_node)
                edges.append((source_node, target_node))
    for node in sorted(nodes):
        label = f"{node}\\nlen={lengths.get(node, 0)}"
        dest_handle.write(f'    "{dot_escape(node)}" [label="{dot_escape(label)}"];\n')
    for source_node, target_node in edges:
        dest_handle.write(f'    "{dot_escape(source_node)}" -> "{dot_escape(target_node)}";\n')
    dest_handle.write("  }\n")


def fastp_json_summary(path: Path) -> dict[str, int]:
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as handle:
        data = json.load(handle)
    before = data.get("summary", {}).get("before_filtering", {})
    after = data.get("summary", {}).get("after_filtering", {})
    return {
        "input_reads": int(before.get("total_reads", 0)),
        "input_bases": int(before.get("total_bases", 0)),
        "clean_reads": int(after.get("total_reads", 0)),
        "clean_bases": int(after.get("total_bases", 0)),
    }


def final_report(paths: PipelinePaths, elapsed: float, logger: RichRunLogger):
    fastp_stats = fastp_json_summary(paths.fastp_json)
    clean_reads = fastp_stats.get("clean_reads", 0)
    reads_per_sec = clean_reads / elapsed if elapsed > 0 and clean_reads else 0
    logger.success(
        f"Pipeline finished in [green]{format_seconds(elapsed)}[/]; clean read throughput "
        f"[green]{reads_per_sec:,.1f} reads/s[/]",
        f"pipeline finished in {format_seconds(elapsed)}; clean read throughput {reads_per_sec:.1f} reads/s",
    )
    if logger.quiet:
        return
    table = Table(title="outputs", box=box.SIMPLE_HEAVY)
    table.add_column("file", style="bold cyan")
    table.add_column("description", style="green")
    rows = [
        (paths.contigs, "all contigs FASTA"),
        (paths.summary, "assembly summary TSV"),
        (paths.run_log, "colored run log mirror"),
        (paths.state_log, "checkpoint state JSONL"),
    ]
    if paths.multipath_gfa.exists():
        rows.append((paths.multipath_gfa, "multipath assembly graph GFA"))
    if paths.multipath_dot.exists():
        rows.append((paths.multipath_dot, "multipath assembly graph DOT"))
    for path, desc in rows:
        table.add_row(str(path), desc)
    Console(width=terminal_log_width()).print(table)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    ensure_inputs(args)
    paths = prepare_paths(args)
    paths.outdir.mkdir(parents=True, exist_ok=True)
    paths.workdir.mkdir(parents=True, exist_ok=True)

    logger = RichRunLogger(paths.run_log, quiet=args.quiet)
    ensure_tools(args, logger)
    digest = params_hash(args)
    checkpoints = Checkpoints(paths.workdir, paths.state_log, digest, args.force, logger)

    logger.params(args, paths, digest)
    logger.info(
        f"Direct assembly mode; log width={terminal_log_width()}",
        f"direct assembly mode; log width={terminal_log_width()}",
    )

    pipeline_start = time.perf_counter()
    progress_console = Console()
    with Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TimeElapsedColumn(),
        console=progress_console,
        transient=False,
    ) as progress:
        coarse = progress.add_task("[cyan]pipeline stages", total=3)
        run_fastp(args, paths, checkpoints, logger)
        progress.advance(coarse)
        read_stats = run_read_combining(args, paths, checkpoints, logger)
        progress.advance(coarse)
        run_direct_assembly(args, paths, read_stats, checkpoints, logger)
        progress.advance(coarse)

    elapsed = time.perf_counter() - pipeline_start
    final_report(paths, elapsed, logger)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
