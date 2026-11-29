"""NCBI E-utilities: search and batched download, within NCBI's limits.

Set NCBI_API_KEY to allow 10 requests per second instead of 3.
"""
import json
import os
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "mapbuilder"
_last = 0.0

# Python from python.org on macOS comes without certificates; use the system's.
_context = ssl.create_default_context()
if not _context.get_ca_certs() and os.path.exists("/etc/ssl/cert.pem"):
    _context.load_verify_locations("/etc/ssl/cert.pem")


def request(endpoint, params, retries=6):
    """POST, so that long lists of accessions fit."""
    global _last
    key = os.environ.get("NCBI_API_KEY")
    params = {**params, "tool": TOOL, **({"api_key": key} if key else {})}
    data = urllib.parse.urlencode(params).encode()
    for attempt in range(retries):
        wait = (0.11 if key else 0.4) - (time.time() - _last)
        if wait > 0:
            time.sleep(wait)
        _last = time.time()
        try:
            with urllib.request.urlopen(BASE + endpoint, data=data, timeout=300, context=_context) as response:
                return response.read().decode("utf-8", errors="replace")
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            code = getattr(error, "code", None)
            if code and code < 500 and code != 429:
                raise
            if attempt == retries - 1:
                raise
            print(f"  NCBI error ({error}); retrying in {2 ** attempt} s")
            time.sleep(2 ** attempt)


def search(term):
    """All accession.version identifiers matching an Entrez query."""
    found = []
    first = json.loads(request("esearch.fcgi", {
        "db": "nuccore", "term": term, "usehistory": "y", "retmax": 0, "retmode": "json"}))["esearchresult"]
    total = int(first["count"])
    while len(found) < total:
        text = request("efetch.fcgi", {
            "db": "nuccore", "WebEnv": first["webenv"], "query_key": first["querykey"],
            "rettype": "acc", "retmode": "text", "retstart": len(found), "retmax": 5000})
        batch = text.split()
        if not batch:
            break
        found.extend(batch)
        print(f"  {len(found):,} / {total:,} accessions")
    return found


def parse_fasta(text):
    """accession (without version) -> sequence."""
    sequences = {}
    for block in text.split(">")[1:]:
        header, _, body = block.partition("\n")
        accession = header.split()[0].split("|")
        accession = next((part for part in reversed(accession) if part), "").split(".")[0]
        sequences[accession] = "".join(body.split()).upper()
    return sequences


def parse_summary(item):
    """One esummary entry: version, definition and the source qualifiers."""
    names = item.get("subtype", "").split("|")
    values = item.get("subname", "").split("|")
    qualifiers = {"organism": item.get("organism", "")}
    for name, value in zip(names, values):
        if name and value:
            qualifiers.setdefault(name, value)
    return {
        "accession": item["accessionversion"].split(".")[0],
        "version": item["accessionversion"],
        "definition": item.get("title", ""),
        "qualifiers": qualifiers,
    }


def fetch_records(accessions):
    """Sequences and metadata. Two quick requests; full GenBank records are far slower."""
    ids = ",".join(accessions)
    sequences = parse_fasta(request("efetch.fcgi", {"db": "nuccore", "id": ids, "rettype": "fasta", "retmode": "text"}))
    for attempt in range(4):
        result = json.loads(request("esummary.fcgi", {"db": "nuccore", "id": ids, "retmode": "json"})).get("result")
        if result:
            break
        time.sleep(2 ** attempt)  # NCBI sometimes answers with an error object
    else:
        raise RuntimeError("NCBI returned no summaries")
    records = []
    for uid in result["uids"]:
        if "accessionversion" not in result[uid]:
            continue
        record = parse_summary(result[uid])
        if record["accession"] in sequences:
            records.append({**record, "sequence": sequences[record["accession"]]})
    return records
