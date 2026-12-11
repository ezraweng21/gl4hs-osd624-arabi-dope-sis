"""Fetch the public OSD-624 count matrix and sample metadata."""

from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from zipfile import ZipFile


DATA_DIR = Path(__file__).resolve().parents[1] / "data"
DOWNLOAD_ENDPOINT = "https://osdr.nasa.gov/geode-py/ws/studies/OSD-624/download"
COUNTS_HASH = "3de8af252ce54394026ed7d9c23d5a5465607dfc96451c7e3ed6509d97a452b9"
METADATA_HASH = "c725959608d07cc2cf0fa7cccceee2f5da55ca85603ca5054a9ac904333c456e"


def download(filename: str) -> bytes:
    query = urlencode({"source": "datamanager", "file": filename})
    with urlopen(f"{DOWNLOAD_ENDPOINT}?{query}", timeout=60) as response:
        return response.read()


def save_verified(path: Path, payload: bytes, checksum: str) -> None:
    if sha256(payload).hexdigest() != checksum:
        raise ValueError(f"OSD-624 checksum mismatch for {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(payload)
    print(f"Saved {path.relative_to(DATA_DIR.parent)}")


def main() -> None:
    counts = download("GLDS-611_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv")
    save_verified(DATA_DIR / "OSD-624_counts.csv", counts, COUNTS_HASH)

    metadata_zip = download("OSD-624_metadata_OSD-624-ISA.zip")
    with ZipFile(BytesIO(metadata_zip)) as archive:
        metadata = archive.read("s_OSD-624.txt")
    save_verified(DATA_DIR / "metadata" / "s_OSD-624.txt", metadata, METADATA_HASH)


if __name__ == "__main__":
    main()
