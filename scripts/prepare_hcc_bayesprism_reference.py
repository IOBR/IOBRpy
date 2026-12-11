#!/usr/bin/env python3
"""Build the IOBRpy HCC BayesPrism reference from the public GSE149614 counts."""

import argparse
import csv
import gzip
from io import StringIO
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import time
from urllib.request import urlopen

import numpy as np


GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149614/suppl/"
COUNTS_FILE = "GSE149614_HCC.scRNAseq.S71915.count.txt.gz"
METADATA_FILE = "GSE149614_HCC.metadata.updated.txt.gz"
OUTPUT_FILES = ("sc_dat.csv.gz", "cell_type_labels.csv", "cell_state_labels.csv")
TUMOR_KEY = "Malignant_hepatocyte"

# Group the published res.3 clusters into the cell types and states used in the reference.
CLUSTER_GROUPS = (
    ((1,), "T_cell", "cytotoxic T lymphocytes"),
    ((2,), "T_cell", "mucosal-associated invariant T"),
    ((3, 4, 12, 22, 24, 43), TUMOR_KEY, "pro-metastatic hepatocyte"),
    ((5,), "Macrophage", "MARCO+ macrophage"),
    ((6,), "Macrophage", "TREM2+ macrophage"),
    ((7,), "Endothelial_cell", "FABP4+ endothelial"),
    ((8, 18, 25, 28), "NK_cell", "natural killer cell"),
    ((9,), "T_cell", "regulatory T"),
    ((10,), "Dendritic_cell", "CD1C+ conventional dendritic cell"),
    ((11,), "T_cell", "intermediate T"),
    ((13,), "T_cell", "effector memory T"),
    ((14,), "T_cell", "tissue-resident memory T"),
    ((15, 17, 19, 27, 42, 47), TUMOR_KEY, "pro-tumorigenic hepatocyte"),
    ((16, 26), "Macrophage", "monocyte-derived macrophage"),
    ((20,), "T_cell", "na\u00efve T"),
    ((21,), "Macrophage", "VEGFA+ macrophage"),
    ((23,), "Macrophage", "MMP9+ macrophage"),
    ((29, 49), "Non_malignant_hepatocyte", "non-malignant hepatocyte"),
    ((30,), "Endothelial_cell", "FCN3+ endothelial"),
    ((31,), "Fibroblast", "COL1A1+ fibroblast"),
    ((32,), "T_cell", "proliferative CD4 T"),
    ((33,), "Fibroblast", "ACTA2+ fibroblast"),
    ((34, 36, 37), "Plasma_cell", "plasma B cell"),
    ((35,), "T_cell", "central memory T"),
    ((38, 39, 41, 44), "Macrophage", "patient-specific macropahge"),
    ((40, 50), "B_cell", "mature B cell"),
    ((45,), "Cholangiocyte", "cholangiocyte"),
    ((46,), "Macrophage", "proliferative macrophage"),
    ((48,), "Endothelial_cell", "SPARC+ endothelial"),
    ((51,), "T_cell", "proliferative CD8 T"),
    ((52,), "Dendritic_cell", "IRF4+ plasmacytoid dendritic cell"),
    ((53,), "Mast_cell", "mastocyte"),
)


def download_geo(filename, directory):
    path = directory / filename
    print(f"Downloading {filename} from GEO ...", flush=True)
    for attempt in range(3):
        try:
            with urlopen(GEO_URL + filename + "?download=1", timeout=60) as response:
                expected_size = response.headers.get("Content-Length")
                with path.open("wb") as target:
                    shutil.copyfileobj(response, target, length=1 << 20)
            if expected_size is not None and path.stat().st_size != int(expected_size):
                raise OSError("incomplete download")
            with path.open("rb") as source:
                if source.read(2) != b"\x1f\x8b":
                    raise OSError("GEO did not return a gzip file")
            return path
        except OSError as error:
            if attempt == 2:
                raise OSError(f"Could not download {filename}: {error}") from error
            time.sleep(attempt + 1)


def read_labels(path):
    cluster_labels = {
        cluster: (cell_type, state)
        for clusters, cell_type, state in CLUSTER_GROUPS
        for cluster in clusters
    }
    labels = {}
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not {"Cell", "site", "res.3"}.issubset(rows.fieldnames or ()):
            raise ValueError(f"{path} must contain the Cell, site, and res.3 columns")
        for row in rows:
            site = row["site"]
            if site not in {"Tumor", "Normal"}:
                continue
            cell = row["Cell"]
            cluster = int(row["res.3"])
            if cluster not in cluster_labels:
                raise ValueError(f"Unexpected GSE149614 cluster {cluster} for cell {cell}")
            cell_type, state = cluster_labels[cluster]
            if cell_type == TUMOR_KEY and site != "Tumor":
                continue
            if not cell or cell in labels:
                raise ValueError(f"Missing or duplicated metadata cell ID: {cell!r}")
            labels[cell] = (cell_type, state)
    if not any(cell_type == TUMOR_KEY for cell_type, _ in labels.values()):
        raise ValueError("Metadata contains no malignant hepatocytes from primary tumors")
    return labels


def stage_counts(counts_path, labels, binary_path):
    opener = gzip.open if counts_path.suffix.lower() == ".gz" else open
    genes = []
    seen_genes = set()
    with opener(counts_path, "rb") as source, binary_path.open("wb") as binary:
        header = source.readline().decode("utf-8-sig")
        cells = next(csv.reader([header], delimiter="\t"), [])
        if cells and cells[0] in ("", "ID", "gene", "Gene"):
            cells = cells[1:]
        if len(set(cells)) != len(cells):
            raise ValueError(f"{counts_path} contains duplicate cell IDs")
        missing = labels.keys() - set(cells)
        if missing:
            raise ValueError(f"{len(missing):,} selected metadata cells are absent from the counts")
        positions = np.array([i for i, cell in enumerate(cells) if cell in labels], dtype=np.intp)
        selected_cells = [cells[i] for i in positions]

        for row in source:
            gene_bytes, _, data = row.partition(b"\t")
            gene = gene_bytes.decode("utf-8").strip('"')
            counts = np.fromstring(data, dtype=np.int32, sep="\t")
            if not gene or counts.size != len(cells) or counts.min() < 0:
                raise ValueError(f"Invalid count row for gene {gene!r} in {counts_path}")
            if gene in seen_genes:
                raise ValueError(f"Duplicate gene {gene!r} in {counts_path}")
            seen_genes.add(gene)
            genes.append(gene)
            counts[positions].tofile(binary)
    if not genes:
        raise ValueError(f"No genes found in {counts_path}")
    return genes, selected_cells


def encode_count_row(cell, row):
    if any(character in cell for character in ',"\r\n'):
        cell = '"' + cell.replace('"', '""') + '"'
    # Encode the numerous single-digit counts in one operation, then insert wider values.
    pairs = np.empty((row.size, 2), dtype=np.uint8)
    pairs[:, 0] = ord(",")
    np.add(row, ord("0"), out=pairs[:, 1], casting="unsafe")
    digits = memoryview(pairs).cast("B")
    chunks = [cell.encode("utf-8")]
    start = 0
    for index in np.flatnonzero(row >= 10):
        stop = 2 * int(index) + 1
        chunks.extend((digits[start:stop], str(row[index]).encode("ascii")))
        start = stop + 1
    chunks.extend((digits[start:], b"\n"))
    return b"".join(chunks)


def write_reference(directory, binary_path, genes, cells, labels):
    counts_path, types_path, states_path = (directory / name for name in OUTPUT_FILES)
    # The source is genes x cells. Transpose from disk in blocks to bound RAM use.
    counts = np.memmap(binary_path, dtype=np.int32, mode="r", shape=(len(genes), len(cells)))
    header = StringIO()
    csv.writer(header, lineterminator="\n").writerow(["ID", *genes])
    with gzip.open(counts_path, "wb", compresslevel=1) as target:
        target.write(header.getvalue().encode("utf-8"))
        for start in range(0, len(cells), 1024):
            stop = min(start + 1024, len(cells))
            block = counts[:, start:stop].T.copy(order="C")
            for cell, row in zip(cells[start:stop], block):
                target.write(encode_count_row(cell, row))

    with types_path.open("w", encoding="utf-8", newline="") as types, states_path.open(
        "w", encoding="utf-8", newline=""
    ) as states:
        type_writer = csv.writer(types, lineterminator="\n")
        state_writer = csv.writer(states, lineterminator="\n")
        for cell in cells:
            cell_type, state = labels[cell]
            type_writer.writerow([cell_type])
            state_writer.writerow([state])


def main():
    parser = argparse.ArgumentParser(description="Build three GSE149614 BayesPrism files in the current directory.")
    parser.add_argument("--counts", type=Path, help="Reuse the GEO counts TSV or TSV.gz instead of downloading it.")
    parser.add_argument("--metadata", type=Path, help="Reuse the GEO metadata TSV or TSV.gz instead of downloading it.")
    args = parser.parse_args()
    destination = Path.cwd()

    try:
        existing = [name for name in OUTPUT_FILES if os.path.lexists(destination / name)]
        if existing:
            raise FileExistsError(f"Output already exists: {', '.join(existing)}")
        with TemporaryDirectory(prefix=".gse149614-", dir=destination) as temporary:
            work = Path(temporary)
            metadata_path = args.metadata or download_geo(METADATA_FILE, work)
            labels = read_labels(metadata_path)
            counts_path = args.counts or download_geo(COUNTS_FILE, work)
            binary_path = work / "counts.bin"
            print("Reading GEO counts ...", flush=True)
            genes, cells = stage_counts(counts_path, labels, binary_path)
            print(f"Writing {len(cells):,} cells and {len(genes):,} genes ...", flush=True)
            write_reference(work, binary_path, genes, cells, labels)
            created = []
            try:
                for name in OUTPUT_FILES:
                    output = destination / name
                    with output.open("xb"):
                        created.append(output)
                for output in created:
                    (work / output.name).replace(output)
            except BaseException:
                for output in created:
                    output.unlink()
                raise
    except (OSError, EOFError, ValueError) as error:
        parser.exit(1, f"error: {error}\n")

    cell_types, states = zip(*(labels[cell] for cell in cells))
    print(f"Created {', '.join(OUTPUT_FILES)} in {destination}")
    print(f"{len(set(cell_types))} cell types, {len(set(states))} cell states. BayesPrism key: {TUMOR_KEY}")


if __name__ == "__main__":
    main()
