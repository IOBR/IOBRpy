#!/usr/bin/env python3
"""Download the ten FASTQ pairs used in the IOBRpy worked example."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory, mkdtemp
import time


# Procedure 1, step 9 (PRJNA1161405). Keep these sample names in the FASTQ filenames.
EXAMPLE_RUNS = (
    ("SRR35344560", "Normal1"),
    ("SRR35344561", "Normal2"),
    ("SRR35344562", "Normal3"),
    ("SRR35344563", "Normal4"),
    ("SRR35344564", "Normal5"),
    ("SRR35344566", "HCC1"),
    ("SRR35344567", "HCC2"),
    ("SRR35344568", "HCC3"),
    ("SRR35344569", "HCC4"),
    ("SRR35344570", "HCC5"),
)
MAX_DOWNLOAD_RETRIES = 3
FAILED_SAMPLES_FILE = "failed_samples.txt"
FAILED_SAMPLES_HEADER = ("sample_name", "srr_accession")


def has_data(path):
    return path.is_file() and path.stat().st_size > 0


class InvalidArchiveError(RuntimeError):
    pass


def find_sra_archive(cache, accession):
    # Some prefetch versions append the accession to the requested output directory.
    for run_dir in (cache, cache / accession):
        for suffix in (".sra", ".sralite"):
            archive = run_dir / f"{accession}{suffix}"
            if has_data(archive):
                return archive
    return None


def validate_archive(archive, validator):
    # vdb-validate may exit successfully for files it does not recognize as SRA.
    signature = b"NCBI.sra"
    try:
        with archive.open("rb") as source:
            if source.read(len(signature)) != signature:
                raise InvalidArchiveError(f"Invalid SRA archive header in {archive}")
        subprocess.run([validator, str(archive)], check=True)
    except subprocess.CalledProcessError as error:
        if error.returncode < 0:
            raise RuntimeError(f"vdb-validate was interrupted while checking {archive}") from error
        raise InvalidArchiveError(
            f"vdb-validate rejected {archive} (exit {error.returncode})"
        ) from error
    except OSError as error:
        raise RuntimeError(f"Could not validate archive {archive}: {error}") from error


def quarantine_cache(cache):
    # Move the whole cache so prefetch also starts without its old resume files.
    try:
        rejected = Path(mkdtemp(prefix=f"{cache.name}-invalid-", dir=cache.parent))
        destination = rejected / cache.name
        try:
            cache.rename(destination)
        except OSError:
            rejected.rmdir()
            raise
    except OSError as error:
        raise RuntimeError(f"Could not move invalid cache {cache}: {error}") from error
    print(f"{cache.name}: moved invalid SRA cache to {destination}", file=sys.stderr, flush=True)


def prefetch_archive(accession, cache, prefetch, validator):
    download_command = [prefetch, accession, "-O", str(cache)]
    print(f"{accession}: downloading SRA archive", flush=True)
    for attempt in range(MAX_DOWNLOAD_RETRIES + 1):
        archive = None
        try:
            subprocess.run(download_command, check=True)
            archive = find_sra_archive(cache, accession)
            if archive is None:
                raise InvalidArchiveError(f"Prefetch did not produce an SRA archive under {cache}")
            validate_archive(archive, validator)
            return archive
        except (subprocess.CalledProcessError, InvalidArchiveError) as error:
            if archive is not None:
                quarantine_cache(cache)
            if attempt == MAX_DOWNLOAD_RETRIES:
                raise
            delay = 2 ** attempt
            print(
                f"{accession}: SRA download failed: {error}. "
                f"Retry {attempt + 1}/{MAX_DOWNLOAD_RETRIES} in {delay}s.",
                file=sys.stderr,
                flush=True,
            )
            time.sleep(delay)


def download_run(accession, destinations, work_dir, threads, prefetch, fasterq, validator, pigz):
    cache = work_dir / accession
    archive = find_sra_archive(cache, accession)
    if archive is not None:
        print(f"{accession}: validating cached archive {archive}", flush=True)
        try:
            validate_archive(archive, validator)
        except InvalidArchiveError as error:
            print(f"{accession}: {error}.", file=sys.stderr, flush=True)
            quarantine_cache(cache)
            archive = None
    if archive is None:
        archive = prefetch_archive(accession, cache, prefetch, validator)

    print(f"{accession}: converting validated archive", flush=True)
    with TemporaryDirectory(prefix=f"{accession}-", dir=work_dir) as scratch:
        scratch = Path(scratch)
        subprocess.run(
            [fasterq, str(archive.parent), "--split-3", "-e", str(threads),
             "-O", str(scratch), "-t", str(scratch), "-p"],
            check=True,
        )
        reads = [scratch / f"{accession}_{mate}.fastq" for mate in (1, 2)]
        if not all(has_data(read) for read in reads):
            raise RuntimeError(f"{accession}: fasterq-dump did not produce two nonempty mates")

        for read, destination in zip(reads, destinations):
            compressed = scratch / destination.name
            if pigz:
                with compressed.open("wb") as target:
                    subprocess.run([pigz, "-1", "-p", str(threads), "-c", str(read)],
                                   stdout=target, check=True)
            else:
                with read.open("rb") as source, gzip.open(compressed, "wb", compresslevel=1) as target:
                    shutil.copyfileobj(source, target, length=1024 * 1024)
            read.unlink()

        # Leave a missing mate missing until the replacement pair is ready.
        for destination in sorted(destinations, key=has_data, reverse=True):
            os.replace(scratch / destination.name, destination)

    shutil.rmtree(cache)


def download_examples(output, threads, batch=1):
    output.mkdir(parents=True, exist_ok=True)
    work_dir = output / ".iobrpy-sra"
    work_dir.mkdir(exist_ok=True)
    lock = work_dir / "download.lock"
    try:
        lock.mkdir()
    except FileExistsError:
        raise RuntimeError(
            f"A download may already be running in {output}. If the process was killed, "
            f"remove the empty lock directory {lock} after confirming it has stopped."
        ) from None

    try:
        runs = []
        for accession, sample in EXAMPLE_RUNS:
            destinations = [output / f"{accession}_{sample}_{mate}.fastq.gz" for mate in (1, 2)]
            if all(has_data(destination) for destination in destinations):
                print(f"{accession} ({sample}): skipping existing FASTQ pair", flush=True)
                cache = work_dir / accession
                if cache.is_dir():
                    shutil.rmtree(cache)
            else:
                runs.append((accession, sample, destinations))

        failed_runs = []
        if runs:
            prefetch = shutil.which("prefetch")
            fasterq = shutil.which("fasterq-dump")
            validator = shutil.which("vdb-validate")
            if not prefetch or not fasterq or not validator:
                raise RuntimeError("Install SRA Toolkit and add prefetch, fasterq-dump, and vdb-validate to PATH.")
            pigz = shutil.which("pigz")

            def process_run(run):
                accession, sample, destinations = run
                print(f"{accession} ({sample}): processing", flush=True)
                try:
                    download_run(accession, destinations, work_dir, threads, prefetch, fasterq, validator, pigz)
                except (RuntimeError, subprocess.CalledProcessError) as error:
                    print(f"{accession} ({sample}): {error}. Continuing with remaining samples.",
                          file=sys.stderr, flush=True)
                    return sample, accession
                return None

            if batch == 1:
                results = list(map(process_run, runs))
            else:
                with ThreadPoolExecutor(max_workers=batch) as executor:
                    results = list(executor.map(process_run, runs))
            failed_runs = [result for result in results if result is not None]

        report_tmp = work_dir / FAILED_SAMPLES_FILE
        with report_tmp.open("w", encoding="utf-8", newline="") as target:
            report = csv.writer(target, delimiter="\t", lineterminator="\n")
            report.writerow(FAILED_SAMPLES_HEADER)
            report.writerows(failed_runs)
        report_tmp.replace(output / FAILED_SAMPLES_FILE)
        return len(EXAMPLE_RUNS), failed_runs
    finally:
        lock.rmdir()


def main():
    parser = argparse.ArgumentParser(
        description="Download the 10 paired-end IOBRpy example samples from SRA (PRJNA1161405).",
        epilog=("Requires SRA Toolkit on PATH. Uses pigz when available, or Python gzip. "
                "Skips existing FASTQ pairs and validates SRA archives before conversion. "
                "Re-downloads invalid cached archives. "
                "Allow space for the output and each concurrent sample's temporary files. "
                f"Retries failed SRA downloads up to {MAX_DOWNLOAD_RETRIES} times. "
                f"Writes {FAILED_SAMPLES_FILE} in the output directory."),
    )
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output directory for FASTQ files")
    parser.add_argument("-t", "--threads", type=int, default=4,
                        help="Threads per sample for fasterq-dump and pigz (default: %(default)s)")
    parser.add_argument("-b", "--batch", type=int, default=1,
                        help="Maximum samples to download and convert concurrently (default: %(default)s)")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if args.batch < 1:
        parser.error("--batch must be at least 1")

    try:
        output = args.output.resolve()
        total, failed_runs = download_examples(output, args.threads, args.batch)
    except (OSError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("Interrupted. Re-run the same command to resume.", file=sys.stderr)
        return 130

    print(f"{total - len(failed_runs)}/{total} FASTQ pairs ready in {output}")
    if failed_runs:
        print(f"{len(failed_runs)} failed samples in {output / FAILED_SAMPLES_FILE}", file=sys.stderr)
        for sample, accession in failed_runs:
            print(f"  {sample}\t{accession}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
