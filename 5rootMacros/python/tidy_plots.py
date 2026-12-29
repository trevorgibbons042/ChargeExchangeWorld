#!/usr/bin/env python3
"""Tidies plots/ after the plot macros (called last by plot.sh).

Merges ke_cut_* csv files, moves extra csv files into csv/, flattens single-item folders.
"""
import csv
import os
import re
import shutil
import sys

CUT_DIR = re.compile(r"^ke_cut_\d+$")


def csv_files(top):
    """(relative path without csv/ segments, absolute path) of every csv under top."""
    for d, _, files in os.walk(top):
        for f in files:
            if f.endswith(".csv"):
                rel = os.path.relpath(os.path.join(d, f), top)
                yield "/".join(p for p in rel.split(os.sep) if p != "csv"), os.path.join(d, f)


def read_tables(members):
    """(cut, rows) of every non empty csv in members, a list of (cut, path)."""
    tables = []
    for cut, path in members:
        with open(path, newline="") as f:
            rows = list(csv.reader(f))
        if rows:
            tables.append((cut, rows))
    return tables


def write_merged(out, tables):
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cut"] + list(tables[0][1][0]))
        for cut, rows in tables:
            for r in rows[1:]:
                w.writerow([cut] + r)


def deepest_first(top):
    return sorted(os.walk(top), key=lambda x: -x[0].count(os.sep))


def merge_cut_folders(area):
    cuts = sorted(c for c in os.listdir(area) if CUT_DIR.match(c) and os.path.isdir(os.path.join(area, c)))
    if len(cuts) < 2:
        return
    groups = {}
    for cut in cuts:
        for rel, path in csv_files(os.path.join(area, cut)):
            groups.setdefault(rel, []).append((cut, path))
    for rel, members in groups.items():
        tables = read_tables(members)
        headers = {tuple(rows[0]) for _, rows in tables}
        if len(headers) != 1:
            continue  # different tables under one name: leave them where they are
        # numbers dropped from path parts (1_theta/stats.csv -> theta_stats.csv)
        out = os.path.join(area, "csv", "_".join(re.sub(r"^\d+_", "", p) for p in rel.split("/")))
        write_merged(out, tables)
        for _, path in members:
            os.remove(path)


def remove_empty(top):
    for d, _, _ in deepest_first(top):
        if d != top and not os.listdir(d):
            os.rmdir(d)


def gather_loose_csv(top):
    for d, _, files in os.walk(top):
        if os.path.basename(d).endswith("csv"):
            continue
        loose = [f for f in files if f.endswith(".csv")]
        if len(loose) > 1:
            os.makedirs(os.path.join(d, "csv"), exist_ok=True)
            for f in loose:
                shutil.move(os.path.join(d, f), os.path.join(d, "csv", f))


def lift_single_items(top):
    changed = True
    while changed:
        changed = False
        for d, _, _ in deepest_first(top):
            if d == top or not os.path.isdir(d):
                continue
            items = os.listdir(d)
            if len(items) != 1 or CUT_DIR.match(os.path.basename(d)):  # the ke_* cut folders keep their names
                continue
            item = items[0]
            parent, name = os.path.split(d)
            target = os.path.join(parent, item if name == "csv" else name + "_" + item)  # a lone csv file needs no csv/ folder
            if os.path.exists(target):
                continue
            shutil.move(os.path.join(d, item), target)
            os.rmdir(d)
            changed = True


def main(top):
    for d, _, _ in os.walk(top):
        merge_cut_folders(d)
    remove_empty(top)
    gather_loose_csv(top)
    lift_single_items(top)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "plots")
