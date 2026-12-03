"""Restore the processed input CSV from the separately supplied CSV parts."""
import hashlib
import json
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / "response_parts.json").read_text(encoding="utf-8"))
    output = root / manifest["response_file"]
    data = []
    common_header = None
    for item in manifest["parts"]:
        part = (root / item["path"]).read_bytes()
        if hashlib.sha256(part).hexdigest() != item["sha256"]:
            raise SystemExit("CSV part does not match the manifest: " + item["path"])
        header, newline, records = part.partition(b"\n")
        if common_header is None:
            common_header = header + newline
        if not newline or header + newline != common_header:
            raise SystemExit("The response parts have inconsistent headers.")
        data.append(records)
    result = common_header + b"".join(data)
    if hashlib.sha256(result).hexdigest() != manifest["sha256"]:
        raise SystemExit("Restored file does not match the supplied input checksum.")
    if output.exists():
        if output.read_bytes() != result:
            raise SystemExit("A different response matrix already exists: " + str(output))
    else:
        scratch = output.with_suffix(".csv.tmp")
        scratch.write_bytes(result)
        scratch.replace(output)
    print("Verified:", output)


if __name__ == "__main__":
    main()
