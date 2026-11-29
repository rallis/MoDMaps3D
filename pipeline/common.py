"""Shared paths and small helpers. Every step reads and writes work/<run>/."""
import argparse
import json
import os
from pathlib import Path

PIPELINE = Path(__file__).resolve().parent
REPO = PIPELINE.parent


def data_folder():
    """Where downloads and results go: outside the repository, as they are large.

    MODMAPS_DATA if set, otherwise a folder named <repository>-data next to the
    repository (the main one, when this is a git worktree).
    """
    if os.environ.get("MODMAPS_DATA"):
        return Path(os.environ["MODMAPS_DATA"]).expanduser().resolve()
    repo = REPO
    dot_git = repo / ".git"
    if dot_git.is_file():  # a worktree: "gitdir: <repository>/.git/worktrees/<name>"
        repo = Path(dot_git.read_text().split(":", 1)[1].strip()).parents[2]
    return repo.parent / f"{repo.name}-data"


WORK = data_folder() / "work"
RECORDS = WORK / "records"  # downloaded sequences, shared by all runs


def parser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("run", help="a name for this analysis, e.g. haplogroups-2026")
    return p


def run_dir(name):
    d = WORK / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_json(path):
    with open(path, encoding="utf-8-sig") as f:
        return json.load(f)


def write_json(path, data):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f)
    tmp.replace(path)  # never leave a half-written file behind


def base_accession(accession):
    return accession.strip().split(".")[0]
