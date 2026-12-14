"""Compare two GI result tables sample by sample (docs/gi_arm_rule.md, "How results are versioned").

usage: gi_compare_versions.py OLD_samples.tsv NEW_samples.tsv OLD_cox.tsv NEW_cox.tsv OUT.md

Reports, per cancer type and SARC histology: n, median GI old/new, share >= 10 and >= 35 old/new, and the number of
samples whose category (<10, 10-<35, >=35) changes; the SARC Cox GI terms old/new; and the samples whose primary GI
moves across a cut-off. No cut-off is tuned; every number is computed from the two tables.
"""
import csv
import statistics as st
import sys


def read(path):
    with open(path, newline="") as f:
        return {r["sample"]: r for r in csv.DictReader(f, delimiter="\t")}


def cat(gi):
    return "<10" if gi < 10 else "10-<35" if gi < 35 else ">=35"


def main():
    old_p, new_p, old_cox, new_cox, out = sys.argv[1:6]
    old, new = read(old_p), read(new_p)
    if set(old) != set(new):
        raise SystemExit(f"sample sets differ: {len(set(old) ^ set(new))} samples")
    groups = {}
    for s, n in new.items():
        groups.setdefault(("project", n["project"]), []).append(s)
        if n.get("histology"):
            groups.setdefault(("SARC histology", n["histology"]), []).append(s)
    lines = ["# GI v1 vs v2 (whole-arm / whole-chromosome rule, docs/gi_arm_rule.md)", "",
             f"{len(new)} samples, identical sample set. Primary setting (log2 +/-0.25, merge on, >= 10 probes); v2 adds the arm rule at 0.90.", ""]
    allc = [(float(old[s]["GI"]), float(new[s]["GI"])) for s in new]
    moved = sum(cat(a) != cat(b) for a, b in allc)
    up = sum(b > a for a, b in allc)
    lines += [f"- Samples whose GI changed: {sum(a != b for a, b in allc)} of {len(allc)}; any increase: {up} (the rule can only remove events).",
              f"- Samples changing category (<10, 10-<35, >=35): {moved} of {len(allc)} ({moved / len(allc):.1%}).",
              f"- Median GI, all samples: {st.median(a for a, _ in allc):.1f} -> {st.median(b for _, b in allc):.1f}.", "",
              "| Group | n | Median GI v1 | Median GI v2 | >= 10 v1 | >= 10 v2 | >= 35 v1 | >= 35 v2 | Category changed |",
              "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for key in sorted(groups, key=lambda k: (k[0] != "SARC histology", k[1])):
        ss = groups[key]
        a = [float(old[s]["GI"]) for s in ss]; b = [float(new[s]["GI"]) for s in ss]
        f = lambda v, c: f"{sum(x >= c for x in v) / len(v):.0%}"
        lines.append(f"| {key[0]} {key[1]} | {len(ss)} | {st.median(a):.1f} | {st.median(b):.1f} | {f(a, 10)} | {f(b, 10)} | "
                     f"{f(a, 35)} | {f(b, 35)} | {sum(cat(x) != cat(y) for x, y in zip(a, b))} |")
    lines += ["", "## SARC Cox models, GI terms", "", "| Endpoint | Model | Term | HR (95% CI) v1 | p v1 | HR (95% CI) v2 | p v2 |",
              "| --- | --- | --- | --- | --- | --- | --- |"]
    def cox(path):
        with open(path, newline="") as f:
            return {(r["cohort"], r["endpoint"], r["model"], r["term"]): r for r in csv.DictReader(f, delimiter="\t")
                    if r["term"].startswith("gi_term")}
    co, cn = cox(old_cox), cox(new_cox)
    for k in sorted(set(co) | set(cn)):
        if k[0] != "SARC":
            continue
        def fmt(r):
            if not r: return "-", "-"
            return f"{float(r['hazard_ratio']):.2f} ({float(r['lower_95']):.2f}-{float(r['upper_95']):.2f})", f"{float(r['p_value']):.3g}"
        a, b = fmt(co.get(k)), fmt(cn.get(k))
        lines.append(f"| {k[1]} | {k[2]} | {k[3]} | {a[0]} | {a[1]} | {b[0]} | {b[1]} |")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {out}: {moved} category changes of {len(allc)}")


if __name__ == "__main__":
    main()
