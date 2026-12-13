#!/usr/bin/env python3
"""Turn text printed by dim4_paste.py back into files.

    dim4_unpaste.py <pasted.txt> <out-dir>

Finds every block in the text, whatever was pasted around it, ignores
spaces, line ends and anything a chat program put at the start of a line,
checks the SHA-256 of the BEGIN line, and extracts the files under
<out-dir>.
"""
import base64
import hashlib
import io
import lzma
import os
import re
import sys
import tarfile


def main():
    text = open(sys.argv[1], encoding="utf-8", errors="replace").read()
    out = sys.argv[2]
    blocks = re.findall(r"BEGIN BLOCK (\d+) of \d+.*?sha256=([0-9a-f]{64}) =====(.*?)\[DIM4SQI-PASTE\] ===== END BLOCK \1", text, re.S)
    if not blocks:
        print("no complete block found (a BEGIN line and its END line are both needed)")
        return 1
    ok = True
    for number, digest, body in blocks:
        packed = base64.b64decode(re.sub(r"[^A-Za-z0-9+/=]", "", body))
        if hashlib.sha256(packed).hexdigest() != digest:
            print(f"block {number}: SHA-256 does not match; the paste is incomplete or altered")
            ok = False
            continue
        with tarfile.open(fileobj=io.BytesIO(lzma.decompress(packed))) as tar:
            names = tar.getnames()
            for m in tar.getmembers():
                target = os.path.realpath(os.path.join(out, m.name))
                if not target.startswith(os.path.realpath(out) + os.sep) or not m.isfile():
                    print(f"block {number}: unexpected entry {m.name}, skipped")
                    continue
                os.makedirs(os.path.dirname(target), exist_ok=True)
                open(target, "wb").write(tar.extractfile(m).read())
        print(f"block {number}: {len(names)} files, SHA-256 verified")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
