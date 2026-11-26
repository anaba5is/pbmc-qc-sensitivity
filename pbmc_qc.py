"""Compare cell-level QC cutoffs on the 10x PBMC3K count matrix."""

import argparse
import csv
import hashlib
import io
import shutil
import tarfile
from bisect import bisect_right
from dataclasses import asdict, dataclass
from itertools import product
from math import log2
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
SOURCE_URL = (
    "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/"
    "pbmc3k_filtered_gene_bc_matrices.tar.gz"
)
ARCHIVE_SHA256 = "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5"
ARCHIVE_NAME = "pbmc3k_filtered_gene_bc_matrices.tar.gz"
RESULT_STEM = "pbmc-qc-sensitivity"
EXPECTED_SHAPE = (32738, 2700)
MIN_GENES = 200
GENE_CAPS = (2000, 2500, 3000)
MITO_CAPS = (3, 5, 10)


@dataclass
class CellMetrics:
    detected_genes: int = 0
    total_umis: int = 0
    mito_umis: int = 0


@dataclass(frozen=True)
class Policy:
    max_genes_exclusive: int
    max_mito_pct_exclusive: int


@dataclass(frozen=True)
class PolicyResult:
    min_genes_inclusive: int
    max_genes_exclusive: int
    max_mito_pct_exclusive: int
    input_barcodes: int
    retained: int
    retained_pct: str
    excluded_any: int
    below_min_genes: int
    at_or_above_max_genes: int
    at_or_above_max_mito_pct: int
    zero_umis: int
    failed_multiple: int


POLICIES = tuple(Policy(genes, mito) for genes, mito in product(GENE_CAPS, MITO_CAPS))
REFERENCE = Policy(2500, 5)


def verify_checksum(path: Path) -> None:
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != ARCHIVE_SHA256:
        raise ValueError(f"Archive SHA-256 mismatch. Expected {ARCHIVE_SHA256}, got {digest}.")


def download_archive() -> Path:
    cache = ROOT / ".cache"
    cache.mkdir(exist_ok=True)
    path = cache / ARCHIVE_NAME
    if path.is_file():
        return path

    with NamedTemporaryFile(dir=cache, suffix=".download", delete=False) as temporary:
        temporary_path = Path(temporary.name)
        try:
            with urlopen(SOURCE_URL, timeout=30) as response:
                shutil.copyfileobj(response, temporary)
            temporary.flush()
            verify_checksum(temporary_path)
            temporary_path.replace(path)
        finally:
            temporary_path.unlink(missing_ok=True)
    return path


def read_cell_metrics(matrix, mito_features: set[int], shape: tuple[int, int]) -> list[CellMetrics]:
    header = matrix.readline().strip()
    if header not in {
        "%%MatrixMarket matrix coordinate integer general",
        "%%MatrixMarket matrix coordinate real general",
    }:
        raise ValueError(f"Unexpected Matrix Market header: {header!r}")

    line = matrix.readline()
    while line.startswith("%"):
        line = matrix.readline()
    features, barcodes, entries = map(int, line.split())
    if (features, barcodes) != shape:
        raise ValueError(f"Matrix shape {(features, barcodes)} differs from {shape}.")

    cells = [CellMetrics() for _ in range(barcodes)]
    observed_entries = 0
    for line in matrix:
        if line.isspace():
            continue
        feature, barcode, count = map(int, line.split())
        if not (1 <= feature <= features and 1 <= barcode <= barcodes and count > 0):
            raise ValueError("Matrix contains an out-of-range coordinate or nonpositive count.")
        observed_entries += 1
        cell = cells[barcode - 1]
        cell.detected_genes += 1
        cell.total_umis += count
        if feature in mito_features:
            cell.mito_umis += count
    if observed_entries != entries:
        raise ValueError(f"Matrix declared {entries} entries and supplied {observed_entries}.")
    return cells


def load_archive(path: Path) -> list[CellMetrics]:
    verify_checksum(path)
    features, barcodes = EXPECTED_SHAPE
    prefix = "filtered_gene_bc_matrices/hg19"
    with tarfile.open(path, "r:gz") as archive:
        with io.TextIOWrapper(archive.extractfile(f"{prefix}/genes.tsv"), encoding="utf-8") as genes:
            symbols = [line.rstrip("\r\n").split("\t")[1] for line in genes]
        if len(symbols) != features:
            raise ValueError(f"Expected {features} feature rows, got {len(symbols)}.")
        mito_features = {index for index, symbol in enumerate(symbols, 1) if symbol.startswith("MT-")}
        if not mito_features:
            raise ValueError("No mitochondrial features found.")
        with io.TextIOWrapper(archive.extractfile(f"{prefix}/matrix.mtx"), encoding="ascii") as matrix:
            return read_cell_metrics(matrix, mito_features, (features, barcodes))


def evaluate(cells: list[CellMetrics], policy: Policy, min_genes: int = MIN_GENES) -> PolicyResult:
    below_min = above_max = above_mito = zero_umis = multiple = retained = 0
    for cell in cells:
        too_few = cell.detected_genes < min_genes
        too_many = cell.detected_genes >= policy.max_genes_exclusive
        no_umis = cell.total_umis == 0
        high_mito = (
            not no_umis
            and 100 * cell.mito_umis >= policy.max_mito_pct_exclusive * cell.total_umis
        )
        failures = sum((too_few, too_many, no_umis, high_mito))
        below_min += too_few
        above_max += too_many
        above_mito += high_mito
        zero_umis += no_umis
        multiple += failures > 1
        retained += failures == 0

    return PolicyResult(
        min_genes,
        policy.max_genes_exclusive,
        policy.max_mito_pct_exclusive,
        len(cells),
        retained,
        f"{100 * retained / len(cells):.4f}",
        len(cells) - retained,
        below_min,
        above_max,
        above_mito,
        zero_umis,
        multiple,
    )


def histogram(values, edges: tuple[int | float, ...]) -> list[int]:
    counts = [0] * (len(edges) - 1)
    for value in values:
        index = bisect_right(edges, value) - 1
        if not 0 <= index < len(counts):
            raise ValueError(f"QC value {value} falls outside its histogram bin range.")
        counts[index] += 1
    return counts


def write_distributions(path: Path, cells: list[CellMetrics]) -> None:
    distributions = (
        (
            "total_umis_log2",
            (log2(cell.total_umis) for cell in cells),
            tuple(edge / 4 for edge in range(36, 57)),
        ),
        (
            "detected_genes",
            (cell.detected_genes for cell in cells),
            tuple(range(0, 3601, 100)),
        ),
        (
            "mitochondrial_umi_pct",
            (100 * cell.mito_umis / cell.total_umis for cell in cells),
            tuple(edge / 2 for edge in range(49)),
        ),
    )
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("metric", "bin_start", "bin_end", "count"))
        for name, values, edges in distributions:
            counts = histogram(values, edges)
            writer.writerows(
                (name, lower, upper, count)
                for lower, upper, count in zip(edges, edges[1:], counts)
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use an existing copy of the verified upstream archive.")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results", help="Directory for the saved CSV tables.")
    args = parser.parse_args()

    try:
        cells = load_archive(args.archive if args.archive else download_archive())
    except (OSError, KeyError, ValueError, tarfile.TarError) as error:
        parser.exit(1, f"Unable to read the upstream PBMC3K archive. {error}\n")

    results = [evaluate(cells, policy) for policy in POLICIES]
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    retention_path = output / f"{RESULT_STEM}-retention.csv"
    distribution_path = output / f"{RESULT_STEM}-distributions.csv"
    write_distributions(distribution_path, cells)
    with retention_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(results[0])), lineterminator="\n")
        writer.writeheader()
        writer.writerows(asdict(result) for result in results)
    reference = results[POLICIES.index(REFERENCE)]
    print(f"Reference policy retained {reference.retained:,}/{reference.input_barcodes:,} barcodes.")
    print(f"Wrote {retention_path} and {distribution_path}.")


if __name__ == "__main__":
    main()
