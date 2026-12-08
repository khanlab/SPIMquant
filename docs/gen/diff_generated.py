#!/usr/bin/env python3
"""Summarise how a change alters the workflow's outputs and rule graphs.

    python docs/gen/diff_generated.py BASE_GENERATED HEAD_GENERATED

compares two docs/generated/ folders (from ``pixi run docs-introspect`` on the
base and the head of a pull request) and prints a Markdown summary: output
files added or removed, outputs that changed rule, kept/temporary status or
scenario, and rules added to or removed from each scenario's graph. CI writes
it to the job summary, since docs/generated/ is no longer committed and so no
longer shows up in the diff.

Prints the counts on stderr as a one-line ``::notice`` for the PR checks.
"""

import csv
import re
import sys
from pathlib import Path


def read_outputs(folder):
    path = Path(folder) / "outputs.tsv"
    if not path.exists():
        return {}
    with open(path) as f:
        return {r["path"]: r for r in csv.DictReader(f, delimiter="\t")}


def read_rules(folder):
    """Scenario name -> set of rule names in its graph."""
    out = {}
    for dot in sorted(Path(folder).glob("rulegraph_*.dot")):
        name = dot.stem[len("rulegraph_") :]
        out[name] = set(re.findall(r'label = "([^"]+)"', dot.read_text()))
    return out


def kept(row):
    return "temporary" if row["temp"] == "yes" else "kept"


def summarise(base, head):
    """Markdown lines and counts for two docs/generated/ folders."""
    bo, ho = read_outputs(base), read_outputs(head)
    added = sorted(set(ho) - set(bo))
    removed = sorted(set(bo) - set(ho))
    changed = []
    for p in sorted(set(bo) & set(ho)):
        diffs = []
        if bo[p]["rule"] != ho[p]["rule"]:
            diffs.append(f"rule `{bo[p]['rule']}` → `{ho[p]['rule']}`")
        if bo[p]["temp"] != ho[p]["temp"]:
            diffs.append(f"{kept(bo[p])} → {kept(ho[p])}")
        if bo[p]["scenario"] != ho[p]["scenario"]:
            diffs.append(f"scenario `{bo[p]['scenario']}` → `{ho[p]['scenario']}`")
        if diffs:
            changed.append((p, diffs))

    br, hr = read_rules(base), read_rules(head)
    rule_lines = []
    for sc in sorted(set(br) | set(hr)):
        plus = sorted(hr.get(sc, set()) - br.get(sc, set()))
        minus = sorted(br.get(sc, set()) - hr.get(sc, set()))
        if sc not in br:
            rule_lines.append(f"- `{sc}`: new scenario ({len(hr[sc])} rules)")
        elif sc not in hr:
            rule_lines.append(f"- `{sc}`: scenario removed")
        elif plus or minus:
            parts = [f"+`{r}`" for r in plus] + [f"−`{r}`" for r in minus]
            rule_lines.append(f"- `{sc}`: " + ", ".join(parts))

    lines = ["## Workflow outputs and rule graphs", ""]
    if not (added or removed or changed or rule_lines):
        lines.append("No change to the output files or rule graphs.")
    else:
        lines.append(
            f"Outputs: **{len(added)} added**, **{len(removed)} removed**, "
            f"**{len(changed)} changed** (from dry runs of `docs/gen/scenarios.yml`)."
        )

        def table(title, rows):
            if not rows:
                return
            lines.extend(["", f"### {title}", "", "| File | Rule | |", "|---|---|---|"])
            for r in rows:
                lines.append(f"| `{r['path']}` | `{r['rule']}` | {kept(r)} |")

        table("Added", [ho[p] for p in added])
        table("Removed", [bo[p] for p in removed])
        if changed:
            lines.extend(["", "### Changed", ""])
            lines.extend(f"- `{p}`: {'; '.join(d)}" for p, d in changed)
        if rule_lines:
            lines.extend(["", "### Rules per scenario", ""] + rule_lines)
    counts = dict(
        added=len(added),
        removed=len(removed),
        changed=len(changed),
        rules=len(rule_lines),
    )
    return lines, counts


def main(argv):
    if len(argv) != 2:
        sys.exit(__doc__)
    lines, c = summarise(*argv)
    print("\n".join(lines))
    print(
        f"::notice title=Workflow outputs::{c['added']} added, {c['removed']} removed, "
        f"{c['changed']} changed; rule graphs changed in {c['rules']} scenario(s). "
        "See the docs job summary.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main(sys.argv[1:])
