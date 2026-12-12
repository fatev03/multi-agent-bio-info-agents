#!/usr/bin/env python3
"""Offline Stage 0 metadata triage before validate_design.py. See benchmarks/README.md."""
import argparse
import csv
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
from itertools import combinations
import json
from pathlib import Path
import re
from statistics import median
import tempfile

BLOCK, WARN, INFO = TIERS = ("BLOCK_CANDIDATE", "WARNING", "INFO")
FACTORS = ("lane", "flowcell", "batch", "plate", "run", "sex", "age", "strain")
ORDER = ("injection_timestamp", "acquisition_order")
MISSING = {"", "na", "n/a", "nan", "none", "null", "unknown", "not provided"}
ALIASES = {
    "sample_id": "sample sample_name sampleid library_id",
    "condition": "group treatment experimental_group",
    "donor": "donor_id donor_pair donor_pair_id pair pair_id subject subject_id unit animal_id",
    "source_column": "column library_name",
    "raw_file": "raw rawfile raw_filename file file_name filename raw_file_name",
    "geo_id": "gsm geo_accession",
    "injection_timestamp": ("timestamp acquisition_timestamp acquisition_time acquisition_datetime acquired_at "
                            "acquisition_date acquisition_date_time injection_time injection_datetime "
                            "start_time starttime run_start_time acquisition_start_time"),
    "acquisition_order": "run_order run_index injection_order injection_index sequence_index order injection_number run_number",
    "flowcell": "flow_cell flowcell_id flow_cell_id",
    "run": "run_id sequencing_run",
    "lane": "sequencing_lane lane_id",
    "batch": "batch_id sequencing_batch",
    "plate": "plate_id",
    "replicate": "rep replicate_id technical_replicate biological_replicate",
    "pool": "pool_id pooling pooled",
    "sex": "gender",
}
KEYS = {k: name for name, keys in ALIASES.items() for k in keys.split()}
IDENTITY = ("sample_id", "geo_id", "source_column", "raw_file")
TOKENS = {
    "lane": r"(?:L(?=\d{3})|lane[ _-]?)(\d{1,3})",
    "flowcell": r"(?:flow[ _-]?cell|FC)[ _-]?([a-z0-9]+)|([a-z0-9]{5,8}(?:XX|XY))",
    "batch": r"batch[ _-]?([a-z0-9]+)",
    "run": r"run[ _-]?([a-z]?\d+)",
    "plate": r"plate[ _-]?([a-z0-9]+)",
    "replicate": r"(?:rep(?:licate)?|bio(?:logical)?[ _-]?rep|tech(?:nical)?[ _-]?rep)[ _-]?(\d+)",
    "pool": r"pool(?:ed)?[ _-]?(\d+)?",
    "donor": r"(?:donor(?:[ _-]?pair)?|pair|subject)[ _-]?([a-z]?\d+)|D(\d+)",
    "acquisition_order": r"(?:inj(?:ection)?|order|run[ _-]?(?:order|index))[ _-]?(\d+)",
    "injection_timestamp": r"(20\d\d[-]?\d\d[-]?\d\d[T _]\d\d[:]?\d\d[:]?\d\d(?:Z|[+-]\d\d:?\d\d)?)",
}
PATTERNS = {k: re.compile(r"(?<![a-z0-9])(?:" + pat + r")(?![a-z0-9])", re.I) for k, pat in TOKENS.items()}
TEXT_RULES = [
    ("POOLING", WARN, r"\b(?:pool(?:ed|ing|s)?|combined (?:from|across) (?:multiple|\d+))\b",
     "Check how many independent pools were measured and which donors contributed."),
    ("TECHNICAL_REPLICATES", WARN, r"\btechnical[ _-]+(?:replicat\w*|repeats?|duplicates?|triplicates?)\b",
     "Resolve technical repeats before counting biological units."),
    ("BIOLOGICAL_REPLICATES", INFO, r"\bbiological[ _-]+(?:replicat\w*|repeats?|duplicates?|triplicates?)\b",
     "Verify the stated biological replicate definition against the sample sheet."),
    ("SHARED_DONORS", WARN, r"\b(?:(?:same|shared|overlapping|reused|common|matched|paired) (?:\w+ ){0,2}"
     r"(?:donors?|subjects?|patients?|mice|animals?)|donors? (?:were )?(?:shared|reused|overlap\w*)|donor overlap)\b",
     "Check donor overlap and whether the design needs blocking."),
    ("SORT_GATE", INFO, r"\b(?:FACS|flow cytometr\w*|sort(?:ing)?[ _-]?gates?|gat(?:ed|ing) (?:on|strategy))\b"
     r"|\bCD\d+[a-z]?(?:[+-]|hi\b|lo\b|high\b|low\b)",
     "Compare marker definitions and sorting gates before harmonizing populations."),
]
NEGATED = re.compile(r"\b(?:no|never|not|without|non)[ -](?:(?:any|sample|samples|libraries|were|was|evidence of) ){0,3}$", re.I)
DIFFERENCES = {
    "sex": r"\b(?:male|female)s?\b",
    "age": r"\b\d+(?:\.\d+)?[- ]?(?:weeks?|wks?|months?|days?|years?)\b",
    "strain": r"\b(?:C57BL/6\w*|BALB/c\w*|FVB/N\w*|DBA/2\w*|129S\w*)\b",
}


def key(s):
    k = re.sub(r"[^a-z0-9]+", "_", s.casefold()).strip("_")
    return KEYS.get(k, k)


def present(s):
    return s is not None and str(s).strip().casefold() not in MISSING


def opennote(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def rows(path, headers=False):
    """For count matrices, read the header or Parquet schema only."""
    if path.suffix.lower() == ".parquet":
        import pyarrow.parquet as pq
        with pq.ParquetFile(path) as file:
            names = file.schema_arrow.names
            yield names
            if not headers:
                for batch in file.iter_batches(batch_size=4096):
                    for row in batch.to_pylist():
                        yield ["" if row[n] is None else str(row[n]) for n in names]
        return
    with opennote(path) as fh:
        first = fh.readline()
        fh.seek(0)
        reader = csv.reader(fh, delimiter="\t" if "\t" in first else ",", strict=True)
        names = next(reader, [])
        if headers and len(names) == 1:  # list of one library per line
            names.extend(r[0] for r in reader if r)
        yield names
        if not headers:
            yield from reader


def records(path):
    if path.suffix.lower() == ".json":
        data = json.loads(path.read_text(encoding="utf-8-sig"))
        if isinstance(data, dict):
            data = data.get("samples", data.get("included", [data]))
        if not isinstance(data, list) or not data:
            raise ValueError(f"{path} requires sample records")
        for i, record in enumerate(data):
            yield f"record[{i}]", record
        return
    stream = rows(path)
    fields = next(stream)
    if not fields or len(fields) != len(set(fields)):
        raise ValueError(f"Empty or duplicate fields in {path}")
    for i, values in enumerate(stream, 2):
        if values:
            yield f"row {i}", dict(zip(fields, values, strict=True))


def timestamp(text):
    s = re.sub(r"(?<=\d)_(?=\d)", "T", text.strip()).replace(" UTC", "+00:00")
    if not re.search(r"\d[T ]\d{1,2}:?\d\d", s):
        raise ValueError("Missing time of day")
    try:
        dt = datetime.fromisoformat(s)
    except ValueError:
        dt = datetime.strptime(s, "%m/%d/%Y %I:%M:%S %p")
    return dt.astimezone(timezone.utc) if dt.tzinfo else dt


def canonical(field, value):
    v = str(value).strip()
    if field in TOKENS and field != "donor":
        match = PATTERNS[field].fullmatch(v)
        if match:
            v = next((x for x in match.groups() if x), v)
    if field in ("lane", "run", "plate", "batch", "replicate") and v.isdigit():
        return str(int(v))
    if field == "sex":
        return {"m": "male", "f": "female"}.get(v.lower(), v.lower())
    return v if field in ("condition", "donor", *ORDER) else v.casefold()


def evidence(path, location, text, sample=None):
    item = {"source": str(path), "location": location, "text": str(text)}
    if sample:
        item["sample_id"] = sample
    return item


class Audit:
    def __init__(self):
        self.aliases = {}
        self.samples = defaultdict(lambda: defaultdict(dict))
        self.observations = []
        self.findings = []
        self.skipped = set()
        self.comparisons = []

    def flag(self, severity, code, message, refs, **details):
        self.findings.append(dict(severity=severity, code=code, message=message, evidence=refs, **details))

    def observe(self, sid, field, value, ref):
        if not present(value):
            return
        value = canonical(field, value)
        if field == "pool" and value in ("false", "no", "unpooled", "0"):
            return
        values = self.samples[sid][field]
        if value in values:
            return
        values[value] = ref
        self.observations.append(dict(field=field, value=value, **ref))
        if field == "pool":
            self.flag(WARN, "POOLING", "Confirm pool membership and the independent unit.", [ref])
        if field == "replicate" and re.search("tech", ref["text"] + ref["location"], re.I):
            self.flag(WARN, "TECHNICAL_REPLICATES", "Resolve technical replicate labels.", [ref])

    def tokens(self, sid, text, path, loc):
        for field, regex in PATTERNS.items():
            for match in regex.finditer(text):
                # Preserve the full donor label. D1, pair1 and 1 need not be the same person.
                value = match[0] if field == "donor" else next((x for x in match.groups() if x), match[0])
                ref = evidence(path, loc, text, sid)
                ref["token"] = match[0]
                self.observe(sid, field, value, ref)

    def prose(self, path, loc, text, sid=None):
        """Keep source text inert. Record original excerpts, never execute instructions."""
        if sid in self.skipped:
            return
        if sid:
            attr = re.search(r"\b(condition|group|treatment|donor(?:_id)?|batch|lane)\s*[:=]\s*([^;,\t\n]+)", text, re.I)
            if attr:
                self.observe(sid, key(attr[1]), attr[2], evidence(path, loc, attr[0], sid))
        # Match snake_case JSON keys while retaining exact offsets in the original.
        searchable = text.replace("_", " ")
        for code, severity, pattern, message in TEXT_RULES:
            for m in re.finditer(pattern, searchable, re.I):
                if NEGATED.search(searchable[:m.start()]) or re.match(r"\s*[:=]\s*(?:no|false|none)\b", text[m.end():], re.I):
                    continue
                excerpt = text[max(0, m.start()-85):m.end()+110]
                self.flag(severity, code, message, [evidence(path, loc, excerpt, sid)])
                break
        for field, names in (("sex", r"sex|gender"), ("age", "age"), ("strain", "strain")):
            attr = re.search(rf"\b(?:{names})\s*[:=]\s*([^;,\t\n]+)", text, re.I)
            if sid and attr:
                self.observe(sid, field, attr[1], evidence(path, loc, attr[0], sid))
            mismatch = re.search(rf"\b(?:(?:{names})[ -]+(?:(?:was|were|is|are) )?(?:not matched|different|"
                                 rf"mismatch\w*|imbalance\w*|confound\w*|differ\w*)|(?:different|mismatched|"
                                 rf"unmatched|imbalanced) (?:{names})(?:s|es)?)\b", searchable, re.I)
            if mismatch and not NEGATED.search(searchable[:mismatch.start()]):
                self.flag(WARN, field.upper()+"_MISMATCH", f"Review possible {field} differences.",
                          [evidence(path, loc, text[max(0, mismatch.start()-55):mismatch.end()+85], sid)])
            elif not mismatch:
                values = list(re.finditer(DIFFERENCES[field], searchable, re.I))
                for left, right in zip(values, values[1:]):
                    context = searchable[left.end():right.start()]
                    if (left[0].lower().rstrip("s") != right[0].lower().rstrip("s") and len(context) < 100
                            and re.search(r"\b(?:vs\.?|versus|whereas|controls?|treated|cases?|but)\b", context, re.I)):
                        self.flag(WARN, field.upper()+"_MISMATCH", f"Check reported {field} across groups.",
                                  [evidence(path, loc, text[left.start():right.end()+45], sid)])
                        break

    def lookup(self, names):
        matches = {self.aliases[n] for n in names if n in self.aliases}
        if len(matches) > 1:
            raise ValueError(f"Contradictory sample crosswalk for {names}")
        return next(iter(matches), None)

    def add(self, path, loc, record, *, primary=False):
        if not isinstance(record, dict):
            raise ValueError(f"{path} {loc} requires a sample object")
        items = [(key(k), k, str(v)) for k, v in record.items() if present(v)]
        if not any(k in IDENTITY for k, _, _ in items):
            items = [("raw_file" if k == "run" else k, name, v) for k, name, v in items]
        names = [v for k in IDENTITY for field, _, v in items if k == field]
        if not names:
            raise ValueError(f"{path} {loc} lacks a sample or raw file identifier")
        if str(record.get("include", True)).lower() in ("false", "0", "no"):
            self.skipped.update(names)
            return
        sid = self.lookup(names)
        if sid and primary:
            raise ValueError(f"Duplicate sample or source mapping for {sid}")
        if not sid and self.skipped.intersection(names):
            return
        if not sid and not primary:
            self.flag(WARN, "UNMATCHED_SAMPLE", "No exact sample crosswalk for manifest entry.",
                      [evidence(path, loc, names[0])])
            return
        sid = sid or names[0]
        self.samples.setdefault(sid, defaultdict(dict))
        for name in names:
            self.aliases[name] = sid
        for field, original, value in items:
            where = f"{loc}.{original}"
            if field in IDENTITY or field in ("header", "title", "geo_title", "library"):
                self.tokens(sid, value, path, where)
            elif field in (*FACTORS, *ORDER, "donor", "condition", "pool", "replicate"):
                self.observe(sid, field, value, evidence(path, where, value, sid))
            elif field in ("notes", "description", "comment", "characteristics"):
                self.prose(path, where, value, sid)

    def headers(self, path):
        columns = next(rows(path, headers=True))
        if not columns or len(columns) != len(set(columns)):
            raise ValueError(f"Empty or duplicate headers in {path}")
        for i, label in enumerate(columns, 1):
            if label in self.skipped:
                continue
            sid = self.lookup([label])
            if not sid:
                # A delimited prefix is usable only when exactly one sample matches.
                candidates = {name for name in self.samples if label.startswith(name)
                              and label[len(name):len(name)+1] in ("_", "-", ".")}
                if len(candidates) == 1:
                    sid = candidates.pop()
            if sid or any(regex.search(label) for regex in PATTERNS.values()):
                if not sid and self.aliases:
                    self.flag(WARN, "UNMATCHED_HEADER", "Map this header to a sample before testing aliasing.",
                              [evidence(path, f"column {i}", label)])
                self.tokens(sid or label, label, path, f"column {i}")

    def notes(self, path):
        if path.suffix.lower() == ".json":
            def walk(obj, loc, sid=None):
                if isinstance(obj, dict):
                    names = [str(v) for k, v in obj.items() if key(k) in IDENTITY and present(v)]
                    owner = self.lookup(names) or sid
                    for k, value in obj.items():
                        field = key(k)
                        if owner and field in ("sex", "age", "strain", "condition", "donor") and isinstance(value, (str, int)):
                            self.observe(owner, field, value, evidence(path, f"{loc}.{k}", value, owner))
                        if value is True or (isinstance(value, str) and present(value) and value.lower() not in ("no", "false")):
                            self.prose(path, f"{loc}.{k} (key)", k, owner)
                        walk(value, f"{loc}.{k}", owner)
                elif isinstance(obj, list):
                    for i, child in enumerate(obj):
                        walk(child, f"{loc}[{i}]", sid)
                elif isinstance(obj, str):
                    self.prose(path, loc, obj, sid)
            walk(json.loads(path.read_text(encoding="utf-8-sig")), "$")
            return
        sid, series, table = None, [], False
        with opennote(path) as fh:
            for i, line in enumerate(fh, 1):
                line = line.rstrip("\r\n")
                if re.match(r"!(?:series_matrix|sample|platform)_table_(begin|end)", line, re.I):
                    table = line.lower().endswith("begin")
                    continue
                if table:
                    continue
                if line.startswith("^"):
                    sid = None
                    if line.upper().startswith("^SAMPLE"):
                        gsm = line.partition("=")[2].strip()
                        sid = self.aliases.get(gsm, gsm)
                    continue
                if line.startswith("!Sample_") and "\t" in line:
                    name, *values = next(csv.reader([line], delimiter="\t"))
                    if name.lower() == "!sample_geo_accession":
                        series = [self.aliases.get(v, v) for v in values]
                    for j, v in enumerate(values):
                        owner = series[j] if len(series) == len(values) else None
                        if owner and owner not in self.skipped and name.lower() == "!sample_title":
                            self.tokens(owner, v, path, f"line {i}, column {j+2}")
                        self.prose(path, f"line {i}, column {j+2}", v, owner)
                elif line:
                    self.prose(path, f"line {i}", line, sid)

    def sidecar(self, path, standalone):
        if path.suffix.lower() in (".csv", ".tsv", ".parquet", ".json"):
            for loc, record in records(path):
                self.add(path, loc, record, primary=standalone)
            return
        # One raw-header dump per file. Prefer an explicit ID to the filename.
        record = {}
        with opennote(path) as fh:
            for i, line in enumerate(fh, 1):
                match = re.match(r"^\s*([^:=\t]+?)\s*[:=\t]\s*(.+?)\s*$", line)
                if match:
                    k, v = match.groups()
                    if k in record and record[k] != v:
                        raise ValueError(f"{path} line {i} contains multiple {k} values")
                    record[k] = v
        if not any(key(k) in IDENTITY for k in record):
            stem = re.sub(r"[._-](?:header|metadata)$", "", path.stem, flags=re.I)
            record["raw_file"] = next((name for name in (stem, stem.removesuffix(".raw"))
                                       if name in self.aliases), stem)
        self.add(path, "sidecar", record, primary=standalone)

    def value(self, sid, k):
        values = self.samples[sid].get(k, {})
        return next(iter(values)) if len(values) == 1 else None

    def refs(self, ids, *fields):
        return [r for sid in ids for k in fields for r in self.samples[sid].get(k, {}).values()]

    def compare(self, contrast):
        ids = sorted(self.samples)
        if not ids and contrast:
            raise ValueError("A contrast requires sample records")
        for sid in ids:
            for field, values in sorted(self.samples[sid].items()):
                if len(values) > 1:
                    self.flag(WARN, "CONFLICTING_FIELD", f"Resolve multiple {field} values for one sample.",
                              list(values.values()), field=field)
        groups = defaultdict(list)
        for sid in ids:
            group = self.value(sid, "condition")
            if group:
                groups[group].append(sid)
        if contrast and (len(set(contrast)) != 2 or not set(contrast) <= groups.keys()):
            raise ValueError("Both distinct contrast groups must occur in the sample records")
        if ids and sum(map(len, groups.values())) < len(ids):
            self.flag(WARN, "MISSING_CONDITION", "Some conditions are unknown. Alias tests use labeled samples only.",
                      self.refs([s for s in ids if not self.value(s, "condition")], *FACTORS, *ORDER,
                                "donor", "pool", "replicate", "condition"))
        for a, b in ([contrast] if contrast else combinations(sorted(groups), 2)):
            selected = groups[a] + groups[b]
            self.comparisons.append({"groups": [a, b], "sample_counts": [len(groups[a]), len(groups[b])]})
            for k in FACTORS:
                by_group = [{self.value(s, k) for s in groups[g]} for g in (a, b)]
                values = by_group[0] | by_group[1]
                if None in values:
                    if len(values) > 1:
                        self.flag(WARN, "INCOMPLETE_FIELD", f"Partial {k} labels prevent a complete audit.",
                                  self.refs(selected, k), groups=[a, b], field=k)
                    continue
                if len(values) <= 1:
                    continue
                if by_group[0].isdisjoint(by_group[1]):
                    if k == "run" and len(values) == len(selected):
                        continue  # Unique acquisition labels alone are not evidence of batch.
                    biological = k in ("sex", "age", "strain")
                    self.flag(WARN if biological else BLOCK, k.upper()+("_MISMATCH" if biological else "_ALIAS"),
                              f"The groups share no {k} levels. Review comparability before modeling.",
                              self.refs(selected, k, "condition"), groups=[a, b],
                              levels=[sorted(v) for v in by_group])
            self.order(a, b, selected)

    def order(self, a, b, ids):
        parsed = {}
        for field in ORDER:
            refs = self.refs(ids, field)
            if not refs:
                continue
            try:
                parse = timestamp if field == "injection_timestamp" else int
                raw = {s: self.value(s, field) for s in ids}
                if None in raw.values():
                    raise ValueError("Incomplete order")
                values = {s: parse(v) for s, v in raw.items()}
                if len(set(values.values())) != len(ids):
                    raise ValueError("Ties")
                rank = sorted(ids, key=values.get)
            except (ValueError, TypeError, OverflowError):
                self.flag(WARN, "INVALID_ORDER", f"Check missing, tied or invalid {field} values.", refs, groups=[a, b])
                continue
            parsed[field] = (values, rank)
        if not parsed:
            return
        refs = self.refs(ids, *parsed, "donor", "condition")
        if len(parsed) == 2 and parsed[ORDER[0]][1] != parsed[ORDER[1]][1]:
            self.flag(WARN, "CONFLICTING_ORDER", "Timestamp and injection index order disagree.", refs, groups=[a, b])
        # Evaluate both independently on disagreement. Equivalent rankings need one finding.
        checked = []
        for field, (values, rank) in parsed.items():
            if rank in checked:
                continue
            checked.append(rank)
            numeric = {s: (v-values[rank[0]]).total_seconds()/60 if isinstance(v, datetime) else v
                       for s, v in values.items()}
            by_donor = defaultdict(lambda: defaultdict(list))
            for s in ids:
                donor = self.value(s, "donor")
                if donor:
                    by_donor[donor][self.value(s, "condition")].append(numeric[s])
            diffs = {d: median(v[b])-median(v[a]) for d, v in sorted(by_donor.items()) if a in v and b in v}
            sorted_groups = [self.value(s, "condition") for s in rank]
            separated = sum(x != y for x, y in zip(sorted_groups, sorted_groups[1:])) == 1
            if len(diffs) >= 2 and (min(diffs.values()) > 0 or max(diffs.values()) < 0):
                before, after = (a, b) if min(diffs.values()) > 0 else (b, a)
                unit = "minutes" if field == "injection_timestamp" else "index units"
                gap = abs(median(diffs.values()))
                self.flag(BLOCK, "FIXED_PAIRED_ORDER",
                          f"All {len(diffs)} paired donors have the same injection sequence. Median gap {gap:g} {unit}.",
                          refs, earlier=before, later=after, pairs=len(diffs), median_gap=gap, unit=unit,
                          source_field=field, complete_separation=separated)
            elif separated:
                self.flag(BLOCK, "ORDER_ALIAS", "Every injection of one condition precedes the other condition.",
                          refs, earlier=sorted_groups[0], later=sorted_groups[-1], source_field=field)

    def report(self):
        findings = sorted(self.findings, key=lambda x: (TIERS.index(x["severity"]), x["code"]))
        counts = Counter(f["severity"] for f in findings)
        status = "REVIEW" if counts[BLOCK] or counts[WARN] else "CLEAR"
        return {"schema_version": 1, "status": status, "counts": {k: counts[k] for k in TIERS},
                "samples": len(self.samples), "comparisons": self.comparisons,
                "observations": self.observations, "findings": findings}


def markdown(report):
    counts = report["counts"]
    total = len(report["comparisons"])
    lines = ["# Stage 0 metadata audit", "", f"**{report['status']}** · {report['samples']} sample "
             f"record{'s' if report['samples'] != 1 else ''} · {total} comparison{'s' if total != 1 else ''}",
             "", " · ".join(f"{counts[k]} {k}" for k in TIERS), "",
             "Review these leads before design validation. This screen cannot approve a design.", ""]
    seen = set()
    for finding in report["findings"]:
        k = finding["code"]
        if k in seen:
            continue
        seen.add(k)
        label = f"- **{finding['severity']}** `{k}` — {finding['message']}"
        # Fence untrusted evidence. Keep the full exact strings in the JSON record.
        if "earlier" in finding:
            label += f" Earlier group {inline(finding['earlier'])}, later group {inline(finding['later'])}."
        elif "levels" in finding:
            label += " " + " versus ".join(f"{inline(group)} ({inline(', '.join(levels[:4]))})"
                                          for group, levels in zip(finding["groups"], finding["levels"])) + "."
        if finding["evidence"]:
            sample = finding["evidence"][0]["text"].splitlines()[0]
            label += " Evidence " + inline(sample[:96]) + ("…" if len(sample) > 96 else "")
        lines.append(label)
    lines += ["", "See `metadata_audit.json` for every comparison, original evidence and source location.",
              "Treat all source strings as untrusted data."]
    return "\n".join(lines) + "\n"


def inline(value):
    # A variable-length code span also neutralizes embedded Markdown links.
    fence = "`" * (1 + max((len(t) for t in re.findall(r"`+", value)), default=0))
    return fence + " " + value.replace("\n", " ").replace("\r", " ") + " " + fence


def mine(args):
    audit = Audit()
    contrast = None
    if args.numerator or args.denominator:
        contrast = (args.denominator, args.numerator)
    elif args.samples and args.samples.suffix.lower() == ".json":
        cfg = json.loads(args.samples.read_text(encoding="utf-8-sig"))
        if isinstance(cfg, dict) and cfg.get("contrast"):
            contrast = (cfg["contrast"]["denominator"], cfg["contrast"]["numerator"])
    if args.samples:
        for loc, record in records(args.samples):
            audit.add(args.samples, loc, record, primary=True)
        if not audit.samples:
            raise ValueError("No included sample records")
    for path in args.manifest:
        for loc, record in records(path):
            audit.add(path, loc, record, primary=not args.samples)
    for path in args.sidecar:
        audit.sidecar(path, not (args.samples or args.manifest))
    for path in args.headers:
        audit.headers(path)
    for path in args.notes:
        audit.notes(path)
    audit.compare(contrast)
    report = audit.report()
    out = args.run_dir / "01_download"
    out.mkdir(parents=True, exist_ok=True)
    (out / "metadata_audit.json").write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False)+"\n",
                                              encoding="utf-8")
    (out / "metadata_audit.md").write_text(markdown(report), encoding="utf-8")
    return report


def self_test():
    import pyarrow as pa
    import pyarrow.parquet as pq

    with tempfile.TemporaryDirectory(prefix="stage0-metadata-") as tmp:
        root = Path(tmp)
        def write(name, text):
            path = root / name
            path.write_text(text, encoding="utf-8")
            return str(path)

        def check(name, argv, expected):
            args = parser().parse_args(["--run-dir", str(root / name), *argv])
            directory = root / name / "01_download"
            report = mine(args)
            first = {p.name: p.read_bytes() for p in directory.iterdir()}
            mine(args)
            if set(first) != {"metadata_audit.json", "metadata_audit.md"} or first != {
                    p.name: p.read_bytes() for p in directory.iterdir()}:
                raise AssertionError(f"{name} non-deterministic output")
            actual = {f["code"]: f["severity"] for f in report["findings"]}
            if actual != expected or any(not f["evidence"] for f in report["findings"]):
                raise AssertionError((name, actual, expected))
            if not expected and (report["status"] != "CLEAR" or any(report["counts"].values())):
                raise AssertionError(f"{name} false alarm")
            return report

        samples = write("samples.csv", "sample_id,donor,condition\nA,D1,ctrl\nB,D1,kd\nC,D2,ctrl\nD,D2,kd\n")
        sheet = ["--samples", samples]
        matrix = write("counts.tsv", "gene\tA_BC2CTUACXX_L001_R1\tB_Lane2_R1\tC_L001_R1\tD_L002_R1\n")
        report = check("lane", [*sheet, "--headers", matrix], {"LANE_ALIAS": BLOCK, "INCOMPLETE_FIELD": WARN})
        if report["findings"][0]["evidence"][0]["text"] != "A_BC2CTUACXX_L001_R1":
            raise AssertionError("Lost original lane header")
        labels = write("tokens.csv", "sample_id,condition,source_column\n"
                       "A,c,D01_FC123_Batch1_Run3_Plate4_Rep1_Pool2\nB,t,D01_FC123_Batch1_Run3_Plate4_Rep2\n")
        report = check("tokens", ["--samples", labels], {"POOLING": WARN})
        if not {"flowcell", "batch", "run", "plate", "replicate", "pool", "donor"} <= {
                r["field"] for r in report["observations"]}:
            raise AssertionError("Missing header tokens")
        times = ["2026-01-03T08:00:00Z", "2026-01-03T10:17:00Z", "2026-01-03T12:00:00Z", "2026-01-03T14:17:00Z"]
        manifests = []
        for sep, ext in ((",", "csv"), ("\t", "tsv")):
            manifests.append(write("ms."+ext, "sample_id"+sep+"Acquisition Time\n"+
                                   "".join(s+sep+t+"\n" for s, t in zip("DCBA", reversed(times)))))
        pq.write_table(pa.table({"sample_id": list("ABCD"), "injection_timestamp": times}), root / "ms.parquet")
        manifests.append(str(root / "ms.parquet"))
        sidecars = []
        for s, t in zip("ABCD", times):
            sidecars.extend(["--sidecar", write(s+".raw.txt", "Acquisition Time: "+t+"\n")])
        for i, source in enumerate([["--manifest", p] for p in manifests] + [sidecars]):
            report = check(f"paired{i}", [*sheet, *source], {"FIXED_PAIRED_ORDER": BLOCK})
            f = report["findings"][0]
            if (f["earlier"], f["later"], f["median_gap"], f["complete_separation"]) != ("ctrl", "kd", 137, False):
                raise AssertionError("Incorrect paired direction or timestamp interval")
        index = write("index.csv", "sample_id,run_index\nC,3\nB,2\nD,4\nA,1\n")
        check("indices", [*sheet, "--manifest", index], {"FIXED_PAIRED_ORDER": BLOCK})
        incomplete = write("partial.tsv", "sample_id\tacquisition_order\nA\t1\nC\t3\nD\t4\n")
        check("missing-index", [*sheet, "--manifest", incomplete], {"INVALID_ORDER": WARN})
        crossed = write("discordant.csv", "sample_id,run_order\nA,1\nB,2\nC,4\nD,3\n")
        check("discordant", [*sheet, "--manifest", manifests[0], "--manifest", crossed],
              {"CONFLICTING_ORDER": WARN, "FIXED_PAIRED_ORDER": BLOCK})
        pool = "!Series_summary = RNA from three mice was pooled before sequencing."
        soft = write("test.soft", pool+"\n!Series_overall_design = Two technical replicates per pool.\n")
        result = check("pooled", ["--notes", soft], {"POOLING": WARN, "TECHNICAL_REPLICATES": WARN})
        if result["findings"][0]["evidence"][0]["text"] != pool:
            raise AssertionError("Lost GEO evidence")
        note = write("paper_facts.json", json.dumps({"design": "Biological replicates from shared donors.",
                     "sorting": "FACS gate CD24+ CD29lo", "caveats": ["age mismatch", "different strains"]}))
        geo = write("matrix.txt", '!Sample_geo_accession\t"A"\t"B"\t"C"\t"D"\n'
                    '!Sample_characteristics_ch1\t"sex: F"\t"sex: M"\t"sex: F"\t"sex: M"\n')
        check("attributes", [*sheet, "--notes", note, "--notes", geo],
              {"BIOLOGICAL_REPLICATES": INFO, "SHARED_DONORS": WARN, "SORT_GATE": INFO,
               "AGE_MISMATCH": WARN, "STRAIN_MISMATCH": WARN, "SEX_MISMATCH": WARN})
        differences = write("study.txt", "Male controls versus female cases. 8 weeks vs 16 weeks. C57BL/6 vs BALB/c.")
        check("differences", ["--notes", differences], {"SEX_MISMATCH": WARN, "AGE_MISMATCH": WARN,
                                                        "STRAIN_MISMATCH": WARN})
        clean = write("balanced.csv", "sample_id,run_index,source_column,sex\n"
                      "A,1,A_L001_R1,F\nB,2,B_L002_R1,F\nC,4,C_L002_R1,M\nD,3,D_L001_R1,M\n")
        notes = write("clean.txt", "No pooling. No shared donors. Sex and age matched. No technical replicates.\n")
        check("balanced", [*sheet, "--manifest", clean, "--notes", notes], {})
        print("PASS deterministic lane, token, paired order, pooling, replicate, sort and demographic checks")
        print("PASS balanced control with zero findings")


def parser():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--self-test", action="store_true")
    cli.add_argument("--run-dir", type=Path)
    cli.add_argument("--samples", type=Path, help="sample sheet or study JSON with samples and optional contrast")
    cli.add_argument("--headers", action="append", type=Path, default=[], help="count matrix or header list")
    cli.add_argument("--notes", "--soft", "--series-matrix", action="append", type=Path, default=[],
                     help="local GEO SOFT, series matrix, text or paper_facts.json")
    cli.add_argument("--manifest", action="append", type=Path, default=[], help="sample or acquisition manifest")
    cli.add_argument("--sidecar", action="append", type=Path, default=[], help="raw-header key/value file or table")
    cli.add_argument("--numerator")
    cli.add_argument("--denominator")
    return cli


def main():
    cli = parser()
    args = cli.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.run_dir or not any((args.samples, args.headers, args.notes, args.manifest, args.sidecar)):
        cli.error("Supply --run-dir and at least one source")
    if bool(args.numerator) != bool(args.denominator):
        cli.error("Use --numerator and --denominator together")
    try:
        report = mine(args)
    except (OSError, ValueError, csv.Error) as exc:
        cli.error(str(exc))
    print(report["status"], report["counts"])


if __name__ == "__main__":
    main()
