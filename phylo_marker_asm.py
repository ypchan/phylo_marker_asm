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


VERSION = "0.1.0"

INPUT_HELP = """
[bold cyan]输入文件格式要求[/bold cyan]

1. 双端 reads
   - 使用 -1/--read1 提供 R1 FASTQ，-2/--read2 提供 R2 FASTQ。
   - 支持 .fastq/.fq 以及 .gz 压缩文件。
   - FASTQ 记录必须为标准 4 行格式；read 名称使用首个空白前字段。
   - R1/R2 最好使用相同 read id；脚本会自动把末尾 /1 和 /2 归一化。

2. phylomarker reference
   - 使用 -r/--markers 提供 marker FASTA。
   - 每条序列的 FASTA header 首个空白前字段作为 marker id。
   - marker id 必须唯一；重复 id 会导致 read 分配和图输出歧义。
   - marker id 可包含特殊字符；输出文件名会自动安全化，但 summary 保留原始 id。

3. 依赖程序
   - fastp: q20 过滤、保留配对 reads，并输出 merged reads。
   - minimap2/minimap: 先将 reads 比对到 marker，再对每个 marker 的 reads 做 all-vs-all overlap。
   - miniasm: 使用过滤后的 overlap PAF 组装。

4. 结果解释
   - <prefix>.contigs.fasta: 所有 marker 的 contig 序列。
   - <prefix>.summary.tsv: 每个 marker 的 reads、overlap、contig 和图结构摘要。
   - <prefix>.multipath.graphs.gfa/.dot: 仅当某些 marker 存在多路径/分叉/多 contig 图时输出。
   - <prefix>.log 和 <prefix>.state.jsonl: 日志、耗时、命令和断点续传状态。
"""

DEFAULT_HELP = """
[bold cyan]默认参数说明[/bold cyan]

质量控制 fastp
  --qphred 20
      Q20 作为合格碱基阈值，传给 fastp --qualified_quality_phred。
  --max-lowq-percent 40
      每条 read 允许低于 Q20 的碱基百分比，传给 fastp --unqualified_percent_limit。
  --min-read-length 50
      fastp 过滤后的最短 read 长度。
  --fastp-compression 6
      fastp 输出 gzip 压缩级别。

marker 比对
  --marker-map-preset sr
      minimap2 将 clean paired reads 和 merged reads 比对到 marker FASTA 的 preset。
  --min-marker-aln 50
      read 分配到 marker 时要求的最短比对块长度。
  --min-marker-identity 0.80
      read 分配到 marker 时要求的最低 PAF identity = matches / block_length。
  --min-marker-mapq 0
      marker 比对的最低 MAPQ。

overlap 和组装
  --ava-preset ava-pb
      minimap2 对同一 marker reads 做 all-vs-all overlap 的 preset。
  --overlap-identity 1.0
      overlap PAF 过滤阈值；1.0 表示 matches 必须等于 block_length，即 100% identity。
  --overlap-length 200
      overlap PAF 过滤阈值；block_length 必须 >= 200 bp。
  --miniasm-min-coverage 1
      miniasm -c 参数，marker reads 常较稀疏，默认降低到 1。
  --min-reads-per-marker 2
      少于 2 条 reads 的 marker 不运行 all-vs-all/miniasm。

性能和断点
  --threads 默认使用全部可用 CPU。
  --max-open-files 64
      binning reads 时最多同时打开的 marker FASTA 文件句柄数。
  未使用 --force 时，脚本会读取 .state.jsonl 和 _work/*.ok，并校验参数 hash 与输出文件后跳过已完成步骤。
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
            ("markers", str(args.markers)),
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
    marker_paf: Path
    marker_counts: Path
    read_map: Path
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
                f"[yellow]{step}[/] checkpoint 参数 hash 不匹配，将重新运行",
                f"{step} checkpoint hash mismatch; rerun",
            )
            return False
        missing = [path for path in outputs if not path.exists()]
        if missing:
            self.logger.warn(
                f"[yellow]{step}[/] checkpoint 存在但输出缺失，将重新运行: {', '.join(str(p) for p in missing)}",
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


class FastaWriterCache:
    def __init__(self, marker_to_path: dict[str, Path], max_open: int):
        self.marker_to_path = marker_to_path
        self.max_open = max_open
        self.cache: collections.OrderedDict[str, object] = collections.OrderedDict()

    def write(self, marker: str, name: str, sequence: str):
        handle = self._get(marker)
        handle.write(f">{name}\n")
        for start in range(0, len(sequence), 100):
            handle.write(sequence[start : start + 100] + "\n")

    def _get(self, marker: str):
        if marker in self.cache:
            handle = self.cache.pop(marker)
            self.cache[marker] = handle
            return handle
        while len(self.cache) >= self.max_open:
            _, old_handle = self.cache.popitem(last=False)
            old_handle.close()
        path = self.marker_to_path[marker]
        path.parent.mkdir(parents=True, exist_ok=True)
        handle = path.open("a", encoding="utf-8", buffering=1024 * 1024)
        self.cache[marker] = handle
        return handle

    def close(self):
        while self.cache:
            _, handle = self.cache.popitem(last=False)
            handle.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False


def build_parser() -> argparse.ArgumentParser:
    default_threads = max(1, os.cpu_count() or 1)
    parser = argparse.ArgumentParser(
        prog="phylo_marker_asm.py",
        formatter_class=RawDescriptionRichHelpFormatter,
        description="""
组装 phylomarker 的轻量 pipeline：
  fastp Q20 paired-read filtering + merging
  minimap2 marker mapping + per-marker all-vs-all overlap
  miniasm assembly with exact-overlap PAF filtering
""",
        epilog="""
示例:
  phylo_marker_asm.py -1 sample_R1.fq.gz -2 sample_R2.fq.gz -r markers.fa -o asm_out -p sample -t 32

更多说明:
  phylo_marker_asm.py --help_input
  phylo_marker_asm.py --help_default
""",
    )

    required = parser.add_argument_group("required")
    required.add_argument("-1", "--read1", required=True, type=Path, help="R1 FASTQ(.gz)")
    required.add_argument("-2", "--read2", required=True, type=Path, help="R2 FASTQ(.gz)")
    required.add_argument("-r", "--markers", required=True, type=Path, help="phylomarker FASTA")
    required.add_argument("-o", "--outdir", required=True, type=Path, help="输出目录")

    optional = parser.add_argument_group("optional")
    optional.add_argument("-p", "--prefix", default=None, help="输出前缀；默认从 R1 文件名推断")
    optional.add_argument("-t", "--threads", type=positive_int, default=default_threads, help=f"CPU 线程数；默认: {default_threads}")
    optional.add_argument("--fastp", default="fastp", help="fastp 程序路径；默认: fastp")
    optional.add_argument("--minimap", default="minimap2", help="minimap/minimap2 程序路径；默认: minimap2")
    optional.add_argument("--miniasm", default="miniasm", help="miniasm 程序路径；默认: miniasm")
    optional.add_argument("--qphred", type=positive_int, default=20, help="fastp 合格碱基 Q 值阈值；默认: 20")
    optional.add_argument(
        "--max-lowq-percent",
        type=nonnegative_int,
        default=40,
        help="每条 read 允许低于 --qphred 的碱基百分比；默认: 40",
    )
    optional.add_argument("--min-read-length", type=positive_int, default=50, help="fastp 过滤后最短 read；默认: 50")
    optional.add_argument("--fastp-compression", type=positive_int, default=6, help="fastp gzip 压缩级别；默认: 6")
    optional.add_argument("--marker-map-preset", default="sr", help="reads-to-marker minimap preset；默认: sr")
    optional.add_argument("--min-marker-aln", type=positive_int, default=50, help="marker PAF 最短 block length；默认: 50")
    optional.add_argument("--min-marker-identity", type=fraction, default=0.80, help="marker PAF 最低 identity；默认: 0.80")
    optional.add_argument("--min-marker-mapq", type=nonnegative_int, default=0, help="marker PAF 最低 MAPQ；默认: 0")
    optional.add_argument("--ava-preset", default="ava-pb", help="per-marker all-vs-all minimap preset；默认: ava-pb")
    optional.add_argument("--overlap-identity", type=fraction, default=1.0, help="overlap PAF 最低 identity；默认: 1.0")
    optional.add_argument("--overlap-length", type=positive_int, default=200, help="overlap PAF 最短 block length；默认: 200")
    optional.add_argument("--miniasm-min-coverage", type=positive_int, default=1, help="miniasm -c；默认: 1")
    optional.add_argument("--min-reads-per-marker", type=positive_int, default=2, help="运行组装所需 marker reads 数；默认: 2")
    optional.add_argument("--max-open-files", type=positive_int, default=64, help="binning 时最多同时打开文件数；默认: 64")
    optional.add_argument("--write-read-map", action="store_true", help="输出 read 到 marker 的明细表；默认: 不输出")
    optional.add_argument("--force", action="store_true", help="忽略 checkpoint，重新运行全部步骤；默认: false")
    optional.add_argument("--quiet", action="store_true", help="减少终端输出，仍写入日志；默认: false")
    optional.add_argument("--help_input", action=ShowRichText, text=INPUT_HELP, help="详细说明输入文件格式要求")
    optional.add_argument(
        "--help_default",
        "--help-default",
        action=ShowRichText,
        text=DEFAULT_HELP,
        help="详细说明默认参数",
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
        marker_paf=outdir / f"{prefix}.marker_hits.paf",
        marker_counts=outdir / f"{prefix}.marker_read_counts.tsv",
        read_map=outdir / f"{prefix}.read_marker.tsv",
        summary=outdir / f"{prefix}.summary.tsv",
        contigs=outdir / f"{prefix}.contigs.fasta",
        multipath_gfa=outdir / f"{prefix}.multipath.graphs.gfa",
        multipath_dot=outdir / f"{prefix}.multipath.graphs.dot",
    )


def ensure_inputs(args: argparse.Namespace):
    for path in (args.read1, args.read2, args.markers):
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
        logger.error(f"缺少依赖程序: [bold red]{', '.join(missing)}[/]")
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
        "markers": file_fingerprint(args.markers),
        "fastp": args.fastp,
        "minimap": args.minimap,
        "miniasm": args.miniasm,
        "qphred": args.qphred,
        "max_lowq_percent": args.max_lowq_percent,
        "min_read_length": args.min_read_length,
        "fastp_compression": args.fastp_compression,
        "marker_map_preset": args.marker_map_preset,
        "min_marker_aln": args.min_marker_aln,
        "min_marker_identity": args.min_marker_identity,
        "min_marker_mapq": args.min_marker_mapq,
        "ava_preset": args.ava_preset,
        "overlap_identity": args.overlap_identity,
        "overlap_length": args.overlap_length,
        "miniasm_min_coverage": args.miniasm_min_coverage,
        "min_reads_per_marker": args.min_reads_per_marker,
        "write_read_map": args.write_read_map,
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


def parse_fasta_names(path: Path) -> list[str]:
    names: list[str] = []
    with open_text_auto(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
                if name:
                    names.append(name)
    if not names:
        raise SystemExit(f"No marker sequence found in FASTA: {path}")
    duplicates = [name for name, count in collections.Counter(names).items() if count > 1]
    if duplicates:
        raise SystemExit("Duplicate marker ids in FASTA: " + ", ".join(duplicates[:10]))
    return names


def unique_safe_names(names: list[str]) -> dict[str, str]:
    used: dict[str, int] = {}
    result: dict[str, str] = {}
    for name in names:
        base = sanitize_token(name)
        count = used.get(base, 0)
        used[base] = count + 1
        result[name] = base if count == 0 else f"{base}_{count + 1}"
    return result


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
            f"命令失败，退出码 [bold red]{completed.returncode}[/]；详见 {stderr_path}",
            f"command failed with exit code {completed.returncode}; see {stderr_path}",
        )
        raise SystemExit(completed.returncode)
    logger.success(f"命令完成，用时 [green]{format_seconds(elapsed)}[/]")
    return elapsed


def run_fastp(args: argparse.Namespace, paths: PipelinePaths, checkpoints: Checkpoints, logger: RichRunLogger) -> float:
    outputs = [paths.clean_r1, paths.clean_r2, paths.merged, paths.fastp_json, paths.fastp_html]
    if checkpoints.done("fastp", outputs):
        logger.success("[green]fastp[/] 已完成，跳过")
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


def run_marker_mapping(
    args: argparse.Namespace,
    paths: PipelinePaths,
    checkpoints: Checkpoints,
    logger: RichRunLogger,
) -> float:
    outputs = [paths.marker_paf]
    if checkpoints.done("marker_mapping", outputs):
        logger.success("[green]marker_mapping[/] 已完成，跳过")
        return 0.0
    cmd = [
        args.minimap,
        "-x",
        args.marker_map_preset,
        "-t",
        str(args.threads),
        "--secondary=no",
        str(args.markers),
        str(paths.clean_r1),
        str(paths.clean_r2),
        str(paths.merged),
    ]
    elapsed = run_command(cmd, paths.marker_paf, paths.external_log, logger)
    checkpoints.mark_done("marker_mapping", outputs, elapsed, {"tool": "minimap", "preset": args.marker_map_preset})
    return elapsed


def parse_marker_hits(
    paf_path: Path,
    marker_names: list[str],
    args: argparse.Namespace,
    read_map_path: Path,
) -> tuple[dict[str, str], dict[str, dict[str, int]]]:
    best: dict[str, tuple[tuple[float, int, int, int], str, str]] = {}
    with paf_path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            qname = fields[0]
            target = fields[5]
            matches = int(fields[9])
            block_len = int(fields[10])
            mapq = int(fields[11])
            if block_len < args.min_marker_aln:
                continue
            if mapq < args.min_marker_mapq:
                continue
            identity = matches / block_len if block_len else 0
            if identity < args.min_marker_identity:
                continue
            read_id = normalize_read_id(qname)
            score = (identity, matches, block_len, mapq)
            current = best.get(read_id)
            if current is None or score > current[0]:
                best[read_id] = (score, target, qname)

    read_to_marker = {read_id: item[1] for read_id, item in best.items()}
    stats = {marker: {"assigned_reads": 0} for marker in marker_names}
    for marker in read_to_marker.values():
        if marker not in stats:
            stats[marker] = {"assigned_reads": 0}
        stats[marker]["assigned_reads"] += 1

    if args.write_read_map:
        with read_map_path.open("w", encoding="utf-8") as handle:
            handle.write("read_id\tmarker\n")
            for read_id, marker in read_to_marker.items():
                handle.write(f"{read_id}\t{marker}\n")
    return read_to_marker, stats


def write_marker_counts(path: Path, marker_names: list[str], stats: dict[str, dict[str, int]]):
    with path.open("w", encoding="utf-8") as handle:
        handle.write("marker\tassigned_read_ids\tbinned_records\tbinned_bases\n")
        for marker in marker_names:
            item = stats.get(marker, {})
            handle.write(
                f"{marker}\t{item.get('assigned_reads', 0)}\t{item.get('binned_records', 0)}\t{item.get('binned_bases', 0)}\n"
            )


def read_marker_counts(path: Path) -> dict[str, dict[str, int]]:
    stats: dict[str, dict[str, int]] = {}
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        index = {name: i for i, name in enumerate(header)}
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            marker = fields[index["marker"]]
            stats[marker] = {
                "assigned_reads": int(fields[index["assigned_read_ids"]]),
                "binned_records": int(fields[index["binned_records"]]),
                "binned_bases": int(fields[index["binned_bases"]]),
            }
    return stats


def bin_reads(
    paths: PipelinePaths,
    marker_names: list[str],
    safe_names: dict[str, str],
    read_to_marker: dict[str, str],
    marker_stats: dict[str, dict[str, int]],
    args: argparse.Namespace,
    logger: RichRunLogger,
):
    marker_to_path = {marker: marker_reads_path(paths, safe_names[marker]) for marker in marker_names}
    for path in marker_to_path.values():
        if path.exists():
            path.unlink()

    sources = [
        ("R1", paths.clean_r1),
        ("R2", paths.clean_r2),
        ("M", paths.merged),
    ]
    total_records = 0
    total_bases = 0
    with FastaWriterCache(marker_to_path, args.max_open_files) as writer:
        for source, fastq_path in sources:
            if not fastq_path.exists():
                continue
            for index, (read_name, sequence) in enumerate(iter_fastq(fastq_path), start=1):
                marker = read_to_marker.get(normalize_read_id(read_name))
                if marker is None or marker not in marker_to_path:
                    continue
                out_name = fasta_header_name(source, index, read_name)
                writer.write(marker, out_name, sequence)
                item = marker_stats.setdefault(marker, {"assigned_reads": 0})
                item["binned_records"] = item.get("binned_records", 0) + 1
                item["binned_bases"] = item.get("binned_bases", 0) + len(sequence)
                total_records += 1
                total_bases += len(sequence)
    logger.info(
        f"binning 完成: [green]{human_int(total_records)}[/] FASTA records, [green]{human_int(total_bases)}[/] bp",
        f"binning completed: {total_records} FASTA records, {total_bases} bp",
    )


def run_binning(
    args: argparse.Namespace,
    paths: PipelinePaths,
    marker_names: list[str],
    safe_names: dict[str, str],
    checkpoints: Checkpoints,
    logger: RichRunLogger,
) -> dict[str, dict[str, int]]:
    outputs = [paths.marker_counts]
    if args.write_read_map:
        outputs.append(paths.read_map)
    if checkpoints.done("read_binning", outputs):
        logger.success("[green]read_binning[/] 已完成，跳过")
        return read_marker_counts(paths.marker_counts)

    start = time.perf_counter()
    read_to_marker, marker_stats = parse_marker_hits(paths.marker_paf, marker_names, args, paths.read_map)
    logger.info(
        f"marker hit 解析完成: [green]{human_int(len(read_to_marker))}[/] read ids assigned",
        f"parsed marker hits: {len(read_to_marker)} read ids assigned",
    )
    bin_reads(paths, marker_names, safe_names, read_to_marker, marker_stats, args, logger)
    write_marker_counts(paths.marker_counts, marker_names, marker_stats)
    elapsed = time.perf_counter() - start
    checkpoints.mark_done(
        "read_binning",
        outputs,
        elapsed,
        {"assigned_read_ids": len(read_to_marker), "markers": len(marker_names)},
    )
    return read_marker_counts(paths.marker_counts)


def marker_reads_path(paths: PipelinePaths, safe_marker: str) -> Path:
    return paths.workdir / f"{safe_marker}.reads.fa"


def marker_raw_paf_path(paths: PipelinePaths, safe_marker: str) -> Path:
    return paths.workdir / f"{safe_marker}.ava.paf"


def marker_filtered_paf_path(paths: PipelinePaths, safe_marker: str) -> Path:
    return paths.workdir / f"{safe_marker}.ovl.filtered.paf"


def marker_gfa_path(paths: PipelinePaths, safe_marker: str) -> Path:
    return paths.workdir / f"{safe_marker}.gfa"


def marker_contig_path(paths: PipelinePaths, safe_marker: str) -> Path:
    return paths.workdir / f"{safe_marker}.contigs.fasta"


def marker_stats_path(paths: PipelinePaths, safe_marker: str) -> Path:
    return paths.workdir / f"{safe_marker}.asm.json"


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


def parse_gfa(gfa_path: Path, contig_path: Path, marker: str, safe_marker: str) -> dict:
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
                    header = f"{safe_marker}|{segment}|marker={safe_marker}|len={length}"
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
        "marker": marker,
        "safe_marker": safe_marker,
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


def write_empty_marker_stats(
    path: Path,
    marker: str,
    safe_marker: str,
    reads: int,
    bases: int,
    status: str,
    reason: str,
):
    stats = {
        "marker": marker,
        "safe_marker": safe_marker,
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
        "status": status,
        "reason": reason,
        "elapsed_sec": 0.0,
    }
    path.write_text(json.dumps(stats, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def assemble_marker(
    marker: str,
    safe_marker: str,
    read_stats: dict[str, int],
    args: argparse.Namespace,
    paths: PipelinePaths,
    checkpoints: Checkpoints,
    logger: RichRunLogger,
) -> dict:
    reads_fa = marker_reads_path(paths, safe_marker)
    raw_paf = marker_raw_paf_path(paths, safe_marker)
    filtered_paf = marker_filtered_paf_path(paths, safe_marker)
    gfa = marker_gfa_path(paths, safe_marker)
    contig_fa = marker_contig_path(paths, safe_marker)
    stats_path = marker_stats_path(paths, safe_marker)
    step = f"asm_{safe_marker}"

    reads = read_stats.get("binned_records", 0)
    bases = read_stats.get("binned_bases", 0)
    outputs = [stats_path]
    if checkpoints.done(step, outputs):
        with stats_path.open(encoding="utf-8") as handle:
            return json.load(handle)

    if reads < args.min_reads_per_marker or not reads_fa.exists():
        write_empty_marker_stats(stats_path, marker, safe_marker, reads, bases, "skipped", "too_few_reads")
        checkpoints.mark_done(step, outputs, 0.0, {"status": "skipped", "reason": "too_few_reads"})
        return json.loads(stats_path.read_text(encoding="utf-8"))

    start = time.perf_counter()
    cmd = [
        args.minimap,
        "-x",
        args.ava_preset,
        "-t",
        str(args.threads),
        str(reads_fa),
        str(reads_fa),
    ]
    run_command(cmd, raw_paf, paths.external_log, logger)
    raw_overlaps, kept_overlaps = filter_overlap_paf(raw_paf, filtered_paf, args.overlap_identity, args.overlap_length)

    if kept_overlaps == 0:
        gfa.write_text("", encoding="utf-8")
        contig_fa.write_text("", encoding="utf-8")
        stats = {
            "marker": marker,
            "safe_marker": safe_marker,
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
        stats_path.write_text(json.dumps(stats, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        checkpoints.mark_done(step, outputs, stats["elapsed_sec"], {"status": "no_contig", "kept_overlaps": kept_overlaps})
        return stats

    cmd = [
        args.miniasm,
        "-f",
        str(reads_fa),
        "-m",
        str(args.overlap_length),
        "-s",
        str(args.overlap_length),
        "-i",
        f"{args.overlap_identity:.6g}",
        "-c",
        str(args.miniasm_min_coverage),
        str(filtered_paf),
    ]
    run_command(cmd, gfa, paths.external_log, logger)
    graph_stats = parse_gfa(gfa, contig_fa, marker, safe_marker)
    elapsed = time.perf_counter() - start
    status = "done" if graph_stats["contigs"] else "no_contig"
    reason = "ok" if graph_stats["contigs"] else "miniasm_no_sequence"
    stats = {
        "marker": marker,
        "safe_marker": safe_marker,
        "reads": reads,
        "bases": bases,
        "raw_overlaps": raw_overlaps,
        "kept_overlaps": kept_overlaps,
        **graph_stats,
        "status": status,
        "reason": reason,
        "elapsed_sec": round(elapsed, 3),
    }
    stats_path.write_text(json.dumps(stats, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    checkpoints.mark_done(step, outputs, elapsed, {"status": status, "contigs": graph_stats["contigs"]})
    return stats


def dot_escape(value: str) -> str:
    return value.replace("\\", "\\\\").replace('"', '\\"')


def append_prefixed_gfa(source: Path, dest_handle, safe_marker: str, marker: str):
    dest_handle.write(f"# marker={marker}\n")
    with source.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S" and len(fields) >= 2:
                fields[1] = f"{safe_marker}__{fields[1]}"
            elif fields[0] == "L" and len(fields) >= 4:
                fields[1] = f"{safe_marker}__{fields[1]}"
                fields[3] = f"{safe_marker}__{fields[3]}"
            elif fields[0] in {"a", "A"} and len(fields) >= 2:
                fields[1] = f"{safe_marker}__{fields[1]}"
            dest_handle.write("\t".join(fields) + "\n")


def append_dot_from_gfa(source: Path, dest_handle, safe_marker: str, marker: str):
    dest_handle.write(f'  subgraph cluster_{safe_marker} {{\n')
    dest_handle.write(f'    label="{dot_escape(marker)}";\n')
    nodes: set[str] = set()
    edges: list[tuple[str, str]] = []
    lengths: dict[str, int] = {}
    with source.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields:
                continue
            if fields[0] == "S" and len(fields) >= 3:
                node = f"{safe_marker}__{fields[1]}"
                nodes.add(node)
                lengths[node] = len(fields[2]) if fields[2] != "*" else gfa_length_from_tags(fields[3:])
            elif fields[0] == "L" and len(fields) >= 4:
                source_node = f"{safe_marker}__{fields[1]}"
                target_node = f"{safe_marker}__{fields[3]}"
                nodes.add(source_node)
                nodes.add(target_node)
                edges.append((source_node, target_node))
    for node in sorted(nodes):
        label = f"{node}\\nlen={lengths.get(node, 0)}"
        dest_handle.write(f'    "{dot_escape(node)}" [label="{dot_escape(label)}"];\n')
    for source_node, target_node in edges:
        dest_handle.write(f'    "{dot_escape(source_node)}" -> "{dot_escape(target_node)}";\n')
    dest_handle.write("  }\n")


def aggregate_outputs(
    marker_names: list[str],
    safe_names: dict[str, str],
    paths: PipelinePaths,
    logger: RichRunLogger,
) -> dict[str, int]:
    if paths.contigs.exists():
        paths.contigs.unlink()
    if paths.summary.exists():
        paths.summary.unlink()
    if paths.multipath_gfa.exists():
        paths.multipath_gfa.unlink()
    if paths.multipath_dot.exists():
        paths.multipath_dot.unlink()

    total_contigs = 0
    total_bases = 0
    multipath_markers = 0
    gfa_handle = None
    dot_handle = None

    with paths.contigs.open("w", encoding="utf-8") as contigs, paths.summary.open("w", encoding="utf-8") as summary:
        summary.write(
            "marker\treads\tbases\traw_overlaps\tkept_overlaps\tcontigs\tcontig_bases\tcontig_n50\t"
            "graph_segments\tgraph_links\tbranch_nodes\tmultipath\tstatus\treason\telapsed_sec\n"
        )
        for marker in marker_names:
            safe_marker = safe_names[marker]
            stats_file = marker_stats_path(paths, safe_marker)
            if stats_file.exists():
                with stats_file.open(encoding="utf-8") as handle:
                    stats = json.load(handle)
            else:
                stats = {
                    "marker": marker,
                    "reads": 0,
                    "bases": 0,
                    "raw_overlaps": 0,
                    "kept_overlaps": 0,
                    "contigs": 0,
                    "contig_bases": 0,
                    "contig_n50": 0,
                    "graph_segments": 0,
                    "graph_links": 0,
                    "branch_nodes": 0,
                    "multipath": False,
                    "status": "missing",
                    "reason": "no_marker_stats",
                    "elapsed_sec": 0.0,
                }
            contig_file = marker_contig_path(paths, safe_marker)
            if contig_file.exists():
                with contig_file.open(encoding="utf-8", errors="replace") as handle:
                    shutil.copyfileobj(handle, contigs)
            total_contigs += int(stats.get("contigs", 0))
            total_bases += int(stats.get("contig_bases", 0))
            if stats.get("multipath"):
                multipath_markers += 1
                if gfa_handle is None:
                    gfa_handle = paths.multipath_gfa.open("w", encoding="utf-8")
                    dot_handle = paths.multipath_dot.open("w", encoding="utf-8")
                    dot_handle.write("digraph phylo_marker_assembly {\n  rankdir=LR;\n  node [shape=box, fontname=\"Helvetica\"];\n")
                append_prefixed_gfa(marker_gfa_path(paths, safe_marker), gfa_handle, safe_marker, marker)
                append_dot_from_gfa(marker_gfa_path(paths, safe_marker), dot_handle, safe_marker, marker)
            summary.write(
                f"{marker}\t{stats.get('reads', 0)}\t{stats.get('bases', 0)}\t{stats.get('raw_overlaps', 0)}\t"
                f"{stats.get('kept_overlaps', 0)}\t{stats.get('contigs', 0)}\t{stats.get('contig_bases', 0)}\t"
                f"{stats.get('contig_n50', 0)}\t{stats.get('graph_segments', 0)}\t{stats.get('graph_links', 0)}\t"
                f"{stats.get('branch_nodes', 0)}\t{stats.get('multipath', False)}\t{stats.get('status', '')}\t"
                f"{stats.get('reason', '')}\t{stats.get('elapsed_sec', 0)}\n"
            )
    if dot_handle is not None:
        dot_handle.write("}\n")
        dot_handle.close()
    if gfa_handle is not None:
        gfa_handle.close()
    logger.info(
        f"聚合输出: [green]{human_int(total_contigs)}[/] contigs, [green]{human_int(total_bases)}[/] bp, "
        f"[green]{human_int(multipath_markers)}[/] multipath markers",
        f"aggregated outputs: {total_contigs} contigs, {total_bases} bp, {multipath_markers} multipath markers",
    )
    return {
        "total_contigs": total_contigs,
        "total_bases": total_bases,
        "multipath_markers": multipath_markers,
    }


def run_assembly(
    args: argparse.Namespace,
    paths: PipelinePaths,
    marker_names: list[str],
    safe_names: dict[str, str],
    marker_counts: dict[str, dict[str, int]],
    checkpoints: Checkpoints,
    logger: RichRunLogger,
    progress: Progress,
):
    outputs = [paths.summary, paths.contigs]
    if checkpoints.done("assembly", outputs):
        logger.success("[green]assembly[/] 已完成，跳过")
        return

    start = time.perf_counter()
    task = progress.add_task("[cyan]assemble markers", total=len(marker_names))
    for marker in marker_names:
        safe_marker = safe_names[marker]
        read_stats = marker_counts.get(marker, {"binned_records": 0, "binned_bases": 0})
        logger.info(f"组装 marker [bold cyan]{marker}[/] reads={read_stats.get('binned_records', 0)}")
        assemble_marker(marker, safe_marker, read_stats, args, paths, checkpoints, logger)
        progress.advance(task)

    aggregate_meta = aggregate_outputs(marker_names, safe_names, paths, logger)
    elapsed = time.perf_counter() - start
    checkpoints.mark_done("assembly", outputs, elapsed, aggregate_meta)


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
        f"全部完成，总用时 [green]{format_seconds(elapsed)}[/]，clean reads 处理效率 "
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
        (paths.summary, "per-marker summary TSV"),
        (paths.marker_counts, "marker read counts TSV"),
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
    marker_names = parse_fasta_names(args.markers)
    safe_names = unique_safe_names(marker_names)

    logger.params(args, paths, digest)
    logger.info(
        f"检测到 [green]{human_int(len(marker_names))}[/] 条 marker；日志宽度={terminal_log_width()}",
        f"detected {len(marker_names)} markers; log width={terminal_log_width()}",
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
        coarse = progress.add_task("[cyan]pipeline stages", total=4)
        run_fastp(args, paths, checkpoints, logger)
        progress.advance(coarse)
        run_marker_mapping(args, paths, checkpoints, logger)
        progress.advance(coarse)
        marker_counts = run_binning(args, paths, marker_names, safe_names, checkpoints, logger)
        progress.advance(coarse)
        run_assembly(args, paths, marker_names, safe_names, marker_counts, checkpoints, logger, progress)
        progress.advance(coarse)

    elapsed = time.perf_counter() - pipeline_start
    final_report(paths, elapsed, logger)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
