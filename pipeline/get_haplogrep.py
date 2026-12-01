#!/usr/bin/env python3
"""Download Haplogrep 3 (MIT licence) into work/tools/, checked against the
checksum of the release.

It needs Java 17 or newer: HAPLOGREP_JAVA, a runtime unpacked under
work/tools/jdk*/, or `java` on the PATH. The haplogroup tree is fetched by
Haplogrep itself on first use.
"""
import hashlib
import io
import os
import ssl
import tarfile
import urllib.request

from common import WORK

VERSION = "3.3.2"
TREE = "phylotree-fu-rcrs@1.3"  # PhyloTree 17, forensic update
SHA256 = "957165143ddd7d6ad9f34cc3af56b784fc236081e031c99bea4a574d6ad70959"
URL = f"https://github.com/genepi/haplogrep3/releases/download/v{VERSION}/haplogrep3-{VERSION}-linux.tar.gz"
TARGET = WORK / "tools" / f"haplogrep-{VERSION}" / "app"
JAR = TARGET / "haplogrep3.jar"  # plain Java, despite the archive's name


def java():
    if os.environ.get("HAPLOGREP_JAVA"):
        return os.environ["HAPLOGREP_JAVA"]
    local = sorted((WORK / "tools").glob("jdk*/app/*/Contents/Home/bin/java"))
    return str(local[-1]) if local else "java"


def main():
    if JAR.exists():
        print(f"already there: {JAR}")
        return
    context = ssl.create_default_context(cafile="/etc/ssl/cert.pem") if os.path.exists("/etc/ssl/cert.pem") else None
    with urllib.request.urlopen(URL, context=context) as response:
        archive = response.read()
    if hashlib.sha256(archive).hexdigest() != SHA256:
        raise SystemExit("the download does not match its checksum")
    TARGET.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        tar.extractall(TARGET, filter="data")
    print(f"-> {JAR}")


if __name__ == "__main__":
    main()
