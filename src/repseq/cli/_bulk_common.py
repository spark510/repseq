"""Shared plumbing for the bulk-BCR pRESTO preprocessing CLI modules
(bulk_abseq.py, bulk_dual_primer.py, bulk_no_umi.py, bulk_single_end.py).

Each of those modules implements a DIFFERENT pRESTO pipeline shape (the
actual sequence of FilterSeq/MaskPrimers/PairSeq/BuildConsensus/AssemblePairs/
CollapseSeq commands, which genuinely differs per protocol and is kept in
each module's own `run_presto_*()` engine function -- that part should NOT
be unified, since it's the one thing that's actually different).

What WAS duplicated across all of them, needlessly, is the outer shell around
that engine: parsing a sample list, setting up per-run/per-sample directories
and log files, looping over samples, and converting the final output fastq(s)
to fasta. That shell is identical for every paired-end protocol (only the
per-sample engine call and its config differ) and identical for every
single-end protocol, so it lives here once as `run_paired_end_cli()` /
`run_single_end_cli()`, parameterized by an `engine` callback each module
supplies.
"""

from __future__ import annotations

import contextlib
import csv
import os
import shutil
import subprocess
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Callable, List, Optional, Sequence, Tuple


def run_cmd(cmd: List[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a") as log_fh:
        subprocess.run(cmd, check=True, stdout=log_fh, stderr=subprocess.STDOUT)


@contextlib.contextmanager
def working_dir(path: Path):
    orig = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(orig)


def ensure_single_dir(paths: List[Path], sample_id: str) -> Path:
    dirs = {p.parent for p in paths}
    if len(dirs) != 1:
        raise ValueError(f"Sample {sample_id} spans multiple directories: {dirs}")
    return next(iter(dirs))


def _reject_multi_row_sample(sample_id: str, sample_rows: list) -> None:
    """Refuse a samplesheet that gives one sample_id several rows (e.g. one
    per sequencing lane).

    The sample list is a flat CSV whose reader takes each filename field as a
    single name, so the previous behaviour -- comma-joining the lane
    filenames into one field -- produced a literal path like
    ``/dir/L1_R1.fq.gz,L2_R1.fq.gz`` that cannot exist, failing later with a
    confusing "file not found" from a pRESTO subprocess. Concatenating lanes
    is the caller's decision (it changes what a "sequence" means downstream),
    so this fails fast and says so instead of guessing.
    """
    if len(sample_rows) > 1:
        raise ValueError(
            f"sample_id {sample_id!r} appears in {len(sample_rows)} samplesheet "
            "rows. One row per sample is required -- concatenate the per-lane "
            "FASTQs into a single R1/R2 pair first, then list that pair."
        )


def escapes_run_dir(target: Path, run_root: Path) -> Path | None:
    """Where `target` really lives if that is outside the run, else None.

    These runs share preprocessing by symlinking one run's data/presto at
    another's -- often at an archived copy on network storage. The symlink
    makes a destructive write look local while it lands in the archive, so
    comparing the *resolved* paths is the only way to see it.

    The boundary is the run directory, not data/presto: data/presto is itself
    the symlink in the usual sharing setup, so resolving it as the boundary
    would place the archive inside "the run" and find nothing wrong. Anchoring
    higher also catches a single sample folder replaced by a symlink.
    """
    real_target = target.resolve()
    # An unresolvable root cannot be shown to contain anything; treat that as
    # escaping rather than as permission to delete.
    try:
        real_root = run_root.resolve(strict=True)
    except OSError:
        return real_target
    if real_target == real_root or real_root in real_target.parents:
        return None
    return real_target


def clear_sample_outdir(path: Path, run_root: Path, presto_root: Path,
                        sample_id: str, note, allow_external: bool = False) -> None:
    """Delete a sample's output directory before recomputing it.

    Every protocol wipes the directory first so a partial previous attempt
    cannot be mistaken for a complete one, which makes this the single most
    destructive line in preprocessing -- and it is reached with a path built
    from the samplesheet. Three things it must not do:

      * reach outside the run. A run whose data/presto is a symlink to another
        run's copy is SHARING that copy, not owning it, and deleting there
        destroys it for every run pointing at it. This actually happened here.
      * delete something that is not a sample output directory. Following a
        symlink blindly is how "clear one sample" becomes "delete the run":
        data/presto/S1 -> the run root resolves to somewhere legitimately
        inside the run, so an inside-the-run test calls it safe and the
        recursive delete then takes aux/, every other sample, everything.
      * silently do nothing. rmtree() refuses to act on a symlink and
        ignore_errors=True hid that, so the log said "removed" while the old
        files stayed and the next run's output landed beside them.

    `note` is called with a log line, after the deletion succeeds -- a log
    written first is a log that lies when the delete raises.
    """
    if not (path.exists() or path.is_symlink()):
        return

    # What will actually be deleted, which for a symlink is not `path`.
    target = path.resolve()

    # Outside-the-run first, because that case has an opt-in and a specific
    # thing to tell the user.
    escaped = escapes_run_dir(path, run_root)
    if escaped is not None and not allow_external:
        raise SystemExit(
            f"refusing to delete {sample_id}'s preprocessing output: {path} "
            f"resolves to {escaped}, outside this run's own directory.\n"
            f"A run whose data/presto is a symlink to another run's copy is "
            f"sharing that copy, not owning it -- recomputing here destroys it "
            f"for every run pointing at it.\n"
            f"If the reads or parameters genuinely changed and every sharer "
            f"should get the new result, pass --allow-external-output TRUE. To "
            f"keep the shared copy, replace the symlink with a real directory "
            f"first."
        )

    # Then: is the thing we are about to delete plausibly THIS sample's own
    # output directory? Following a symlink blindly is how "clear one sample"
    # becomes "delete the run" -- data/presto/S1 -> the run root resolves to
    # somewhere legitimately inside the run, so the check above calls it safe
    # and the recursive delete then takes aux/, every other sample, the lot.
    # It qualifies if it sits under this run's presto root (following that
    # root's own symlink, since data/presto pointing at an archive is the
    # normal sharing setup) or if it is at least named after the sample.
    try:
        presto_real = presto_root.resolve(strict=True)
    except OSError:
        presto_real = presto_root
    # Inside the run, the target must be under the presto root -- full stop.
    # The name-only fallback exists for the ONE legitimate outside-the-run
    # shape (a per-sample symlink into an archive), which has already had to
    # pass --allow-external-output above. Accepting a name match for an in-run
    # path let data/presto/S1 -> data/raw/S1 through, and the delete then took
    # the raw reads.
    under_presto = presto_real in target.parents
    named_archive = escaped is not None and target.name == sample_id
    if not (under_presto or named_archive):
        raise SystemExit(
            f"refusing to delete {sample_id}'s preprocessing output: {path} "
            f"resolves to {target}, which is neither under {presto_real} nor "
            f"named after the sample.\n"
            f"Deleting it would remove something other than this sample's "
            f"output. Replace the symlink with a real directory, or point it "
            f"at that sample's own folder."
        )

    if path.is_symlink():
        if target.is_dir():
            shutil.rmtree(target, ignore_errors=True)
        path.unlink(missing_ok=True)
        leftover = target.exists() or path.is_symlink()
    else:
        shutil.rmtree(path, ignore_errors=True)
        leftover = path.exists()
    if leftover:
        # Nothing downstream can tell a leftover file from a fresh one, so
        # stop rather than produce a mixture of two runs' output. Checked on
        # the symlink branch too: unlink() always succeeds, so testing the
        # link alone would never notice a half-deleted target.
        raise SystemExit(
            f"could not clear {path} before recomputing {sample_id}; "
            f"refusing to write a mixture of two runs' output"
        )
    note(f"    Removed pre-existing folder for {sample_id}\n")


def validate_sample_id(sample_id: str) -> str:
    """Reject sample ids that would escape (or erase) the output directory.

    Each sample's output directory is wiped with ``shutil.rmtree`` before its
    run, and the path is built as ``path_output_pa / sample_id`` straight from
    the samplesheet. Without this check:
      * ``""`` collapses the join to the shared ``data/presto`` directory
        itself, so the wipe deletes EVERY previously-computed sample;
      * ``"../x"`` escapes the run's output tree;
      * ``"/etc"`` makes ``Path.__truediv__`` discard the left operand
        entirely and target an absolute path.
    ``rmtree(..., ignore_errors=True)`` means all of that would be silent.
    A blank sample_id is trivially reachable -- the samplesheet reader only
    skips rows that are entirely empty, so a row with a blank sample_id but
    filled filenames round-trips fine.
    """
    sid = str(sample_id).strip()
    if not sid:
        raise ValueError(
            "empty sample_id in sample list: refusing to run, because the "
            "per-sample output path would collapse to the shared output "
            "directory and its cleanup step would delete other samples."
        )
    if sid in (".", "..") or "/" in sid or "\\" in sid or Path(sid).is_absolute():
        raise ValueError(
            f"unsafe sample_id {sample_id!r}: must be a plain directory name "
            "(no '/', '\\', '..', and not absolute) -- it is used directly as "
            "an output directory that gets deleted and recreated."
        )
    return sid


def fastq_to_fasta(fastq_path: Path, log_path: Path, script: Optional[Path] = None) -> None:
    """Convert FASTQ to FASTA. Handles both .fastq and .fastq.gz.
    Falls back to built-in implementation if the external script fails."""
    import gzip

    if script and script.exists():
        try:
            run_cmd([str(script), str(fastq_path)], log_path)
            return
        except subprocess.CalledProcessError:
            with log_path.open("a") as fh:
                fh.write("  fastq2fasta script failed; using built-in converter.\n")

    fasta_path = fastq_path.with_name(
        fastq_path.name.replace(".fastq.gz", ".fasta").replace(".fastq", ".fasta")
    )
    opener = gzip.open if str(fastq_path).endswith(".gz") else open
    with opener(fastq_path, "rt") as fq, fasta_path.open("w") as fa:
        while True:
            header = fq.readline()
            if not header:
                break
            seq = fq.readline()
            fq.readline()   # +
            fq.readline()   # qual
            fa.write(">" + header[1:])
            fa.write(seq)


# ---------------------------------------------------------------------------
# Paired-end (R1 + R2) sample list I/O
# ---------------------------------------------------------------------------

def read_sample_list(path: Path) -> List[Tuple[str, Path, str, str]]:
    samples: List[Tuple[str, Path, str, str]] = []
    with path.open() as handle:
        reader = csv.reader(handle)
        for row in reader:
            if not row:
                continue
            sample_id, directory, r1, r2 = row[:4]
            samples.append((sample_id, Path(directory), r1, r2))
    return samples


def write_sample_list_from_samplesheet(samplesheet: Path, out_path: Path) -> None:
    """Generate sample_list_<proj>.csv from a CSV/TSV samplesheet
    (columns: sample_id, filename_R1, filename_R2)."""
    with samplesheet.open() as handle:
        sample = handle.read(1024)
        delimiter = "\t" if "\t" in sample else ","
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        rows = [row for row in reader if any(row.values())]
    required = {"sample_id", "filename_R1", "filename_R2"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"Missing required columns in samplesheet: {', '.join(sorted(missing))}")
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["sample_id"]].append(row)

    with out_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        for sample_id, sample_rows in grouped.items():
            _reject_multi_row_sample(sample_id, sample_rows)
            r1_paths = [Path(r["filename_R1"]) for r in sample_rows]
            r2_paths = [Path(r["filename_R2"]) for r in sample_rows]
            dir_path = ensure_single_dir(r1_paths + r2_paths, sample_id)
            writer.writerow([sample_id, str(dir_path),
                             r1_paths[0].name, r2_paths[0].name])


# ---------------------------------------------------------------------------
# Single-end sample list I/O
# ---------------------------------------------------------------------------

def read_sample_list_single(path: Path) -> List[Tuple[str, Path, str]]:
    """Read a single-end sample list: sample_id, directory, filename (3 columns).
    Unlike read_sample_list(), there is no R1/R2 pair -- one file per sample."""
    samples: List[Tuple[str, Path, str]] = []
    with path.open() as handle:
        reader = csv.reader(handle)
        for row in reader:
            if not row:
                continue
            sample_id, directory, filename = row[:3]
            samples.append((sample_id, Path(directory), filename))
    return samples


def write_sample_list_from_samplesheet_single(samplesheet: Path, out_path: Path) -> None:
    """Generate a 3-column sample_list_<proj>.csv from a CSV/TSV samplesheet
    (columns: sample_id, filename -- NOT filename_R1/filename_R2)."""
    with samplesheet.open() as handle:
        sample = handle.read(1024)
        delimiter = "\t" if "\t" in sample else ","
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        rows = [row for row in reader if any(row.values())]
    required = {"sample_id", "filename"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"Missing required columns in samplesheet: {', '.join(sorted(missing))}")
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["sample_id"]].append(row)

    with out_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        for sample_id, sample_rows in grouped.items():
            _reject_multi_row_sample(sample_id, sample_rows)
            paths = [Path(r["filename"]) for r in sample_rows]
            dir_path = ensure_single_dir(paths, sample_id)
            joined = paths[0].name
            writer.writerow([sample_id, str(dir_path), joined])


# ---------------------------------------------------------------------------
# Shared CLI drivers
# ---------------------------------------------------------------------------
# Every bulk_*.py main() does the same four things around its own engine:
#   1. set up path_proj/aux/data-presto directories
#   2. resolve (or generate, from --samplesheet) the sample list, log a header
#   3. loop over samples, wipe any pre-existing per-sample output dir, call
#      the protocol's engine function once per sample
#   4. convert the engine's final output fastq(s) to fasta
# The only things that vary are: the engine call itself (and its protocol-
# specific config), an optional hook to rewrite the input paths before the
# engine runs (bulk_abseq.py's phix removal), and the log header lines.

PairedEngine = Callable[..., None]
# Called as engine(sample_id=..., r1=..., r2=..., outdir=..., nproc=..., log_path=...)
# -- by KEYWORD, not position: each protocol's run_presto_*() places its own
# primer/threshold parameters at different positions in its signature (they
# vary per protocol), so binding those via functools.partial and then calling
# positionally here would collide. Keyword names line up across every engine
# (sample_id, r1, r2, outdir, nproc, log_path all mean the same thing
# everywhere), so calling by keyword is what actually composes safely.

PreEngineHook = Callable[[int, str, Path, Path, Path], Tuple[Path, Path]]
# (idx, sample_id, raw_r1, raw_r2, path_aux) -> (input_r1, input_r2)


def run_paired_end_cli(
    *,
    project_id: str,
    top_dir: Path,
    nproc: int,
    samplesheet: Optional[Path],
    module_log_tag: str,
    header_lines: Sequence[str],
    engine: PairedEngine,
    final_fastq_names: Callable[[str], Sequence[str]],
    fastq2fasta_script: Optional[Path] = None,
    pre_engine_hook: Optional[PreEngineHook] = None,
) -> None:
    """Shared outer shell for a paired-end (R1+R2) bulk preprocessing CLI.

    `engine(sample_id, r1, r2, outdir, nproc, log_path)` is the protocol-
    specific pRESTO command sequence; bind its other config (primers,
    thresholds, coord, ...) via functools.partial before passing it in.
    """
    path_root = Path(top_dir).expanduser().resolve()
    path_proj = path_root / project_id
    path_aux = path_proj / "aux"
    path_output_pa = path_proj / "data" / "presto"
    for p in (path_proj, path_aux, path_output_pa):
        p.mkdir(parents=True, exist_ok=True)

    path_list = path_aux / f"sample_list_{project_id}.csv"
    if samplesheet:
        write_sample_list_from_samplesheet(samplesheet, path_list)

    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")
    path_log = path_aux / f"log_bcr_{module_log_tag}_{timestamp}.log"

    try:
        run_cmd(["MaskPrimers.py", "--version"], path_log)
    except FileNotFoundError:
        with path_log.open("a") as fh:
            fh.write("MaskPrimers.py not found; continuing.\n")
    with path_log.open("a") as fh:
        fh.write(f"NPROC={nproc}\n")
        fh.write(f"Sample list: {path_list.name}\n")
        for line in header_lines:
            fh.write(line + "\n")

    samples = read_sample_list(path_list)
    with path_log.open("a") as fh:
        fh.write(f"N_LINES: {len(samples)}\n")

    for idx, (sample_id, path_raw, fn_r1, fn_r2) in enumerate(samples, start=1):
        sample_id = validate_sample_id(sample_id)
        raw_1 = path_raw / fn_r1
        raw_2 = path_raw / fn_r2
        with path_log.open("a") as fh:
            fh.write(f"IDX: {idx}; CUR_ID: {sample_id}\n")
            fh.write(f" - R1: {raw_1}\n")
            fh.write(f" - R2: {raw_2}\n")

        if pre_engine_hook is not None:
            input_1, input_2 = pre_engine_hook(idx, sample_id, raw_1, raw_2, path_aux)
        else:
            input_1, input_2 = raw_1, raw_2

        log_pa = path_aux / f"log_PA_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
        path_output_pa_id = path_output_pa / sample_id

        def _note(line: str) -> None:
            with path_log.open("a") as fh:
                fh.write(line)

        clear_sample_outdir(path_output_pa_id, path_proj, path_output_pa,
                            sample_id, _note)

        engine(sample_id=sample_id, r1=input_1, r2=input_2,
               outdir=path_output_pa_id, nproc=nproc, log_path=log_pa)

        with path_log.open("a") as fh:
            fh.write("    Converting output fastq to fasta\n")
        for fastq_name in final_fastq_names(sample_id):
            fastq_to_fasta(path_output_pa_id / fastq_name, log_pa, script=fastq2fasta_script)

    with path_log.open("a") as fh:
        fh.write("Finished\n")


SingleEndEngine = Callable[..., None]
# Called as engine(sample_id=..., seq=..., outdir=..., nproc=..., log_path=...)
# -- by keyword; see PairedEngine's note above for why.


def run_single_end_cli(
    *,
    project_id: str,
    top_dir: Path,
    nproc: int,
    samplesheet: Optional[Path],
    module_log_tag: str,
    header_lines: Sequence[str],
    engine: SingleEndEngine,
    final_fastq_names: Callable[[str, Path], Sequence[str]],
) -> None:
    """Shared outer shell for a single-end bulk preprocessing CLI (one fastq
    file per sample, no R1/R2 pairing -- see read_sample_list_single()).

    `final_fastq_names(sample_id, raw_seq_path)` gets the raw input path too
    (not just sample_id) since the output suffix (.fastq vs .fastq.gz)
    mirrors whatever compression the raw input had.
    """
    path_root = Path(top_dir).expanduser().resolve()
    path_proj = path_root / project_id
    path_aux = path_proj / "aux"
    path_output_pa = path_proj / "data" / "presto"
    for p in (path_proj, path_aux, path_output_pa):
        p.mkdir(parents=True, exist_ok=True)

    path_list = path_aux / f"sample_list_{project_id}.csv"
    if samplesheet:
        write_sample_list_from_samplesheet_single(samplesheet, path_list)

    timestamp = datetime.now().strftime("%m%d%Y_%H%M%S")
    path_log = path_aux / f"log_bcr_{module_log_tag}_{timestamp}.log"

    try:
        run_cmd(["MaskPrimers.py", "--version"], path_log)
    except FileNotFoundError:
        with path_log.open("a") as fh:
            fh.write("MaskPrimers.py not found; continuing.\n")
    with path_log.open("a") as fh:
        fh.write(f"NPROC={nproc}\n")
        fh.write(f"Sample list: {path_list.name}\n")
        for line in header_lines:
            fh.write(line + "\n")

    samples = read_sample_list_single(path_list)
    with path_log.open("a") as fh:
        fh.write(f"N_LINES: {len(samples)}\n")

    for idx, (sample_id, path_raw, fn) in enumerate(samples, start=1):
        sample_id = validate_sample_id(sample_id)
        raw_seq = path_raw / fn
        with path_log.open("a") as fh:
            fh.write(f"IDX: {idx}; CUR_ID: {sample_id}\n")
            fh.write(f" - SEQ: {raw_seq}\n")

        log_pa = path_aux / f"log_PA_{idx}_{sample_id}_{datetime.now():%m%d%Y_%H%M%S}.log"
        path_output_pa_id = path_output_pa / sample_id

        def _note(line: str) -> None:
            with path_log.open("a") as fh:
                fh.write(line)

        clear_sample_outdir(path_output_pa_id, path_proj, path_output_pa,
                            sample_id, _note)

        engine(sample_id=sample_id, seq=raw_seq, outdir=path_output_pa_id,
               nproc=nproc, log_path=log_pa)

        with path_log.open("a") as fh:
            fh.write("    Converting output fastq to fasta\n")
        for fastq_name in final_fastq_names(sample_id, raw_seq):
            fastq_to_fasta(path_output_pa_id / fastq_name, log_pa)

    with path_log.open("a") as fh:
        fh.write("Finished\n")
