#!/usr/bin/env python3
"""Download Haplogrep 2.4.0 (MIT licence, includes PhyloTree 17) into work/tools/.

It runs on Java 8 or newer. The package comes from the Bioconda channel and is
checked against the checksum the channel publishes.
"""
import hashlib
import json
import ssl
import tarfile
import urllib.request

from common import WORK

NAME = "noarch/haplogrep-2.4.0-hdfd78af_0.tar.bz2"
TARGET = WORK / "tools" / "haplogrep-2.4.0"
JAR = TARGET / "bin" / "haplogrep.jar"


def fetch(url, context):
    with urllib.request.urlopen(url, timeout=600, context=context) as response:
        return response.read()


def main():
    if JAR.exists():
        print(f"already there: {JAR}")
        return
    context = ssl.create_default_context()
    if not context.get_ca_certs():
        context.load_verify_locations("/etc/ssl/cert.pem")
    listing = json.loads(fetch("https://api.anaconda.org/package/bioconda/haplogrep", context))
    expected = next(f["md5"] for f in listing["files"] if f["basename"] == NAME)
    data = fetch("https://conda.anaconda.org/bioconda/" + NAME, context)
    if hashlib.md5(data).hexdigest() != expected:
        raise SystemExit("checksum does not match the published one")
    TARGET.mkdir(parents=True, exist_ok=True)
    archive = TARGET / "package.tar.bz2"
    archive.write_bytes(data)
    with tarfile.open(archive) as tar:
        # Only the program itself.
        member = tar.getmember("bin/haplogrep.jar")
        if not member.isfile():
            raise SystemExit("unexpected package contents")
        tar.extract(member, TARGET)
    archive.unlink()
    print(f"-> {JAR}")


if __name__ == "__main__":
    main()
