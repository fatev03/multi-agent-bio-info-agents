"""Read what a clause asserts about a count or a known ID, so audit_claims can compare it with the ledger.

Each quantity ("20 genes", "six patients", "all genes", "0 of 20") or ID list ("donors D4 and D5") is bound to the
predicates in its own clause. A predicate is one of sig, notsig, removed, retained, tested or input.
"""
import re

# Count nouns and the ledger axis each one refers to.
AXIS = {"donor": "donors", "patient": "donors", "subject": "donors", "participant": "donors", "individual": "donors",
        "sample": "samples", "specimen": "samples", "cell": "cells", "attempt": "attempts", "model": "attempts",
        **dict.fromkeys(("feature", "gene", "protein", "protein group", "peak", "transcript", "deg", "hit"), "features")}
NOUN = (r"(?:protein\s+groups?|individuals|(?:donor|patient|subject|participant|sample|specimen|feature|gene|protein|peak|"
        r"transcript|cell|attempt|model|deg|hit)s?)\b")
# "Two cell types" counts types and "three gene sets" counts sets. Neither counts cells or genes.
COMPOUND = (r"(?!\s+(?:types?|lines?|groups?|sets?|subsets?|pathways?|states?|clusters?|populations?|family|families|modules?|"
            r"signatures?|programs?|panels?|lists?|cohorts?|cultures?|cycles?|ontolog\w+|symbols?|class|classes)\b)")
_FUNCTION = (r"(?:were|was|are|is|be|been|had|have|has|did|do|does|of|in|for|from|with|and|or|but|by|per|to|that|which|who|"
             r"across|among|the|a|an|than|at|on|as|after|before|we|they|not|no|all|every|each|between|into|if|when|while|because)")
NP = re.compile(rf"\s+(?P<adj>(?:(?!{_FUNCTION}\b)[a-z][a-z-]*\s+){{0,5}}?)(?P<noun>{NOUN})(?!\s+{NOUN}){COMPOUND}", re.I)

_CORRECTION = r"(?:fdr|bh|thresholds?|cut-?offs?|corrections?|significan\w+|adjust\w+|multiple[- ]testing|q-?values?|criteri\w+)"
_QC = r"(?:qc|quality|filter\w*|expression|detection|count|prevalence|coverage|completeness|support|minimum)"
SIG = (rf"(?:\bsignifican(?:t|tly|ce)\b|\b(?:in|non)significan\w+|\bdifferential(?:ly)?[- ]\w+|(?-i:\bDE\b)|"
       rf"\b(?:dys|mis)-?regulat\w+|\b(?:up|down)[- ]?regulat\w+|\bchang(?:e|ed|es|ing)\b|\balter(?:ed|ations?)\b|"
       rf"\bdiffer(?:ed|s|ing)?\b|\b(?:fdr|bh|padj|q-?values?|adjusted\s+p)\b|\b(?:induced|repressed)\b|"
       rf"\b(?:increased|decreased|elevated|reduced|higher|lower)\s+(?:expression|abundance|levels?|accessibility)|"
       rf"\b(?:pass|met\b|meet|reach|surviv|clear|cross|satisf|achiev|attain|exceed|retain)\w*\s+(?:(?!{_QC})[\w-]+\s+){{0,5}}?{_CORRECTION})")
_LATE = rf"\b(?:remain|retain|surviv|left|kept)\w*\s+after\s+[^,;]*{_CORRECTION}"
REMOVED = (r"(?:exclu(?:ded|sions?)|remov(?:ed|als?)|dropped|drop-?outs?|discarded|filtered|omitted|omissions?|eliminat(?:ed|ion)|"
           r"withdr[ae]wn?|withdrawals?|reject(?:ed|ions?)|censored|disqualified|outliers?|pruned|set\s+aside|"
           r"(?:left|taken|thrown|screened|ruled)\s+out|lost(?!\s+(?:significance|expression|signal))|"
           rf"fail(?:ed|s|ing|ures?)?(?!\s+(?:to\b(?!\s+(?:pass|meet)\b[^,;]*{_QC})|(?:the\s+)?{_CORRECTION})))")
PREDICATE = (rf"\b(?:(?P<removed>{REMOVED})|(?P<retained>retain(?:ed|s|ing)?|kept|remain(?:ed|s|ing)?|included|analy[sz]ed|"
             rf"left|surviv(?:ed|es|ing)|pass(?:ed|es|ing)?|(?:met|meet(?:s|ing)?)(?=\s+(?:the\s+)?(?:inclusion|{_QC})))|(?P<tested>tested)|"
             r"(?P<input>input|ingested|original(?:ly)?|initial(?:ly)?|enrolled|recruited))\b")
_PLAIN = re.sub(r"\?P<\w+>", "?:", PREDICATE)
_NEGATION = re.compile(r"\b(?:not(?!\s+only)|never|cannot|neither|nor|no(?!\s+(?:doubt|exception))|non(?=-)|(?:non|in)(?=significan)|"
                       rf"fail(?:ed|s|ing)?(?=\s+(?:to\b|(?:the\s+)?{_CORRECTION}))|"
                       r"without(?=\s+(?:any\s+)?(?:significan|differential|chang|reach|pass|alter)))|n't\b", re.I)
# Testing for an effect is not a claim that the effect was found.
_PURPOSE = re.compile(r"(?<=\btested)\s+(?:for|in)\s+(?:differential\s+\w+|significan\w+|chang\w+|dysregulation)|"
                      r"\b(?:for|in|to|by|before|via)\s+(?:\w+\s+){0,2}?(?:significance|differential\s+\w+|fdr|bh)\s+"
                      r"(?:test|analys|model|estimat|adjust|correct)\w*", re.I)
_SUBORDINATE = re.compile(r"\b(?:after|before|because|since|when|while|whereas|although|following|despite|due\s+to|owing\s+to|"
                          r"prior\s+to|leaving|until)\b", re.I)
_OPPOSITE = {"removed": "retained", "retained": "removed", "sig": "notsig"}
_AUX = (r"(?:were|was|are|is|had|have|has|been|be|being|did|do|does|must|should|could|to|not|never|also|then|later|"
        r"subsequently|finally|further|all|both)")
STARTS = re.compile(rf"\s*(?:(?:they|these|those|which|that|who|it|each|an?)\s+)*(?:{_AUX}\s+)*(?:{SIG}|{_PLAIN})", re.I)
_JOINT = re.compile(r"(\s*(?:[,;:()–—]|\s-\s|\b(?:and|but|or|nor|yet|then)\b)+\s*)", re.I)
_BARE_AUX = re.compile(rf"^\s*(?:{_AUX}\s*)*$", re.I)

_LEAD = (r"(?:\s+(?:the|both|a\s+total\s+of|another|only|just|additional|all|these|those|at\s+least|more\s+than|over|about|"
         r"approximately|nearly|almost|around|exactly))*")
_VERBS = {
    "removed": (r"(?:exclud(?:ed|es?|ing)|remov(?:ed|es?|ing)|drop(?:ped|s|ping)?|discard(?:ed|s|ing)?|"
                r"filter(?:ed|s|ing)?(?:\s+out)?|omit(?:ted|s|ting)?|eliminat(?:ed|es?|ing)|withdr(?:ew|aw|awing)|"
                r"reject(?:ed|s|ing)?|censor(?:ed|s|ing)?|los(?:t|ing)|"
                r"(?:removal|exclusion|loss|omission|elimination|withdrawal|rejection|failure|dropout)\s+of)"),
    "retained": r"(?:retain(?:ed|s|ing)?|kept|keep(?:s|ing)?|leaving|analy[sz](?:ed|es?|ing))"}
# An active verb takes what follows as its object. "Was removed" and "donors removed" do not.
_PASSIVE = rf"(?:were|was|are|is|be|been|being|not|{NOUN[:-2]}|\d[\d,]*)"
_OPEN = {kind: re.compile(rf"(?:^|(?<=[^\w]))(?P<before>{_PASSIVE}\s+)?{verb}{_LEAD}(?P<nouns>(?:\s+{NOUN})*)\s*$", re.I)
         for kind, verb in _VERBS.items()}
_SIG_OPEN = re.compile(rf"(?:{SIG})[^,;.]*\b(?:reached|passed|met|achieved|attained|found|seen|detected|observed|identified|"
                       r"present|shown|exhibited|displayed|occurred)\b[^,;.]*\b(?:by|in|for|among|across|with)(?:\s+(?:the|all))*\s*$", re.I)
LABEL = re.compile(r"(?:^|[.;,|\n(])\s*(?P<label>[^.;,|\n:=()]{0,80}?)\s*(?:\([^()]*\)\s*)?[:=]\s*$")

QUANTITY = re.compile(r"(?<![\w.,/<>≤≥-])(?P<number>\d{1,3}(?:,\d{3})+|\d+)(?![\w%-]|\.\d|,\d{3})|"
                      r"\b(?P<word>all|every|each|most|(?:the|a)\s+majority|many|several|multiple|numerous|some|half|no|none|"
                      r"(?:tens|dozens|scores|hundreds|thousands)(?=\s+of))\b", re.I)
PARTITIVE = re.compile(r"\s+(?:out\s+)?of\s+(?:(?:the|these|those|all|our|its)\s+)*(?:(?P<total>\d[\d,]*)(?![\w%]|\.\d))?", re.I)
AT_LEAST = re.compile(r"\b(?:at\s+least|no\s+fewer\s+than|a\s+minimum\s+of)\s*$", re.I)
MORE = re.compile(r"\b(?:more\s+than|over)\s*$", re.I)
_METRIC = re.compile(r"\b(?:p|padj|fdr|q|[pq]-?val(?:ue)?s?|log2?fc|effect)\s*[:=]\s*$", re.I)
WINDOW = 400  # characters of context on each side, so that long unpunctuated text stays linear
_COORDINATED = re.compile(r"(?:,|and|or|plus|as\s+well\s+as|&|\s)+", re.I)

# A PubMed or PMC number is a citation only when the words around it end there. In "PMID 20 genes" it is a count.
CITATION = re.compile(r"(?:\bPMIDs?[:#=\s_.*`-]*|pubmed\.ncbi\.nlm\.nih\.gov/(?:pubmed/)?|/pubmed/|(?P<pmc>\bPMC))(?P<id>\d+)", re.I)
_SPACE = re.compile(r"\s*")
_ATTACHED = re.compile(rf"[\w%]|[.,/-]\w|\s*[-–—]\s*\d|\s*(?:%|[×x*]\s*\d)|\s*[(\[]\s*{NOUN}", re.I)
_CONTINUES = re.compile(r"\s(?:and(?!\s+(?:\d|more|over))|which|is|was|has|also|reports|describes|shows|finds|identifies|lists|"
                        r"suggests)\b", re.I)
_ENDS = re.compile(r"\s*(?:$|[]).,;:?!|\"'”’…–—([}]|-\s)|\n(?![a-z])")


def citations(text, known):
    """(text for the number checks, cited PMIDs, numbers written as citations but used as counts).

    known holds the PMIDs with a receipted record. Only those leave the text. Every other number stays, set apart from
    its prefix, so the number checks still see it."""
    parts, cited, counts, last = [], [], [], 0
    for match in CITATION.finditer(text):
        end = match.end()
        gap = _SPACE.match(text, end)
        lead = "\n" if "\n" in gap[0] else gap[0][:1]
        after = lead+re.sub(r"[*_`~]", "", text[gap.end():gap.end()+WINDOW].removeprefix("" if lead else "/"))
        counted = (re.search(r"[=<>≤≥≈~]\s*$", text[max(0, match.start()-4):match.start()]) or _ATTACHED.match(after) or
                   not _CONTINUES.match(after) and (NP.match(after) or not _ENDS.match(after)))
        number = match["id"].lstrip("0") or "0"
        if counted:
            counts.append(number)
        elif match["pmc"]:
            continue
        else:
            cited.append(number)
        if counted or number not in known:
            parts += [text[last:match.start("id")], " ", match["id"], " " if text[end:end+1].isalpha() else ""]
        else:
            parts += [text[last:match.start()], "PMID"]
        last = end
    return "".join(parts)+text[last:], cited, counts


def axis(noun):
    noun = re.sub(r"\s+", " ", noun.lower())
    return AXIS[noun[:-1] if noun.endswith("s") else noun]


def soft_wrap(text):
    """Join a wrapped line to the next one without moving any offset."""
    return re.sub(r"(?<=[\w,)])[ \t]*\n[ \t]*(?=[a-z(])", lambda m: " "*len(m[0]), text)


def predicates(clause, features=True, every=False, negated=False):
    """Kinds asserted by one clause. A label or modifier asserts all of its words, a clause its first predicate."""
    clause = _PURPOSE.sub(lambda m: " "*len(m[0]), clause)
    late = re.search(_LATE, clause, re.I)
    sub = None if every else _SUBORDINATE.search(clause)
    clause = clause if late or not sub else clause[:sub.start()]
    result = []

    def add(kind, at):
        odd = (sum(m.start() < at for m in _NEGATION.finditer(clause)) + negated) % 2
        result.append(_OPPOSITE.get(kind, "un"+kind) if odd else kind)
    sig = re.search(SIG, clause, re.I) if features else None
    late = late if features else None
    if late:
        add("sig", late.start())
    elif sig:
        # "Insignificant" carries its negation inside the matched word.
        add("sig", sig.start()+(3 if re.match("(?:in|non)signif", sig[0], re.I) else 0))
    for match in re.finditer(PREDICATE, clause, re.I):
        kind = match.lastgroup or next(k for k, v in match.groupdict().items() if v)
        if late or (sig and sig.start() <= match.start() < sig.end()):
            continue
        if kind == "retained" and match[0].lower().startswith("pass") and features:
            if not re.match(rf"\s+(?:the\s+)?(?:[\w-]+\s+){{0,2}}?{_QC}", clause[match.end():], re.I):
                kind = "sig"
        add(kind, match.start())
        if not every:
            break
    return result


def following(text, features, entity_next):
    """Predicates after a subject, including coordinated ones that do not introduce a new subject."""
    # An illustrative aside does not end the subject's clause.
    text = re.sub(r"\(\s*(?:including|such as|e\.g\.|i\.e\.)(?=\s|,)[^()]*\)", " ", text, flags=re.I)
    parts = _JOINT.split(text)
    kinds, negated, waiting = [], False, False
    for i in range(0, len(parts), 2):
        chunk, joint = parts[i], parts[i-1] if i else ""
        if entity_next and i == len(parts)-1:
            # "... and excluded D5": the last verb belongs to the next object.
            for pattern in _OPEN.values():
                match = pattern.search(chunk)
                if match and not match["before"]:
                    chunk = chunk[:match.start()]
        if i and not waiting and not STARTS.match(chunk):
            # Skip an aside between commas: "D5, the last control, was excluded".
            aside = not kinds and "," in joint and i+1 < len(parts) and "," in parts[i+1] and re.match(
                r"\s*(?:an?|the|our|including|like|as|with|per|for|by|on|after|following|due|owing|because|despite)\b", chunk, re.I)
            if chunk.strip() and not aside:
                break
            continue
        carry = negated and bool(re.search(r"\b(?:or|nor)\b", joint, re.I))
        kinds += predicates(chunk, features, negated=carry)
        negated = carry or bool(_NEGATION.search(chunk))
        # "Were, after QC, removed": the auxiliary still waits for its verb.
        waiting = not kinds and (waiting or bool(chunk.strip() and _BARE_AUX.match(chunk)))
    return kinds


def preceding(text):
    """Kind of an active verb or label that governs what comes next, and whether it was a label."""
    for kind, pattern in _OPEN.items():
        match = pattern.search(text)
        if match and not match["before"]:
            return [kind], None
    if _SIG_OPEN.search(text):
        clause = re.split(r"[,;]", text)[-1]
        return predicates(clause, every=False), None
    label = LABEL.search(text)
    if label:
        noun = re.search(NOUN, label["label"], re.I)
        key = axis(noun[0]) if noun else None
        kinds = predicates(label["label"], key in (None, "features"), every=True)
        if noun and re.match("(?:deg|hit)s?", noun[0], re.I) and not {"sig", "notsig"} & set(kinds):
            kinds.append("sig")
        return kinds, key
    return [], None


def sentences(text):
    start = 0
    # Fixed-width checks keep illustrative abbreviations attached to their clause.
    for match in re.finditer(r"(?<=[.!?])(?<!\be\.g\.)(?<!\bi\.e\.)\s+|\n|$", text, re.I):
        if text[start:match.start()].strip():
            yield start, text[start:match.start()]
        start = match.end()


def quantities(sentence, last=None):
    """Each counted subject in a sentence with its axis and asserted kinds."""
    found, at = [], 0
    for match in QUANTITY.finditer(sentence):
        if match.start() < at:
            continue
        after, word = sentence[match.end():match.end()+WINDOW], (match["word"] or "").lower()
        prefix = sentence[max(0, match.start()-WINDOW):match.start()]
        if word and re.search(r"\bnot\s+$", prefix, re.I):
            continue
        if re.search(r"\b(?:nearly|almost|virtually|practically)\s+$", prefix, re.I) and word in ("all", "every", "each"):
            word = "most"
        if word and re.match(r"\s+(?:the\s+)?\d", after):
            continue  # "All 20 genes" counts 20
        if not word and _METRIC.search(prefix):
            continue
        part = PARTITIVE.match(after)
        noun = NP.match(after, part.end() if part else 0) if part else NP.match(after)
        if part and not noun and not part["total"]:
            # "20 of the genes": the noun follows the article directly.
            noun = NP.match(" "+after[part.end():])
            shift = part.end()-1 if noun else 0
        else:
            shift = 0
        item = dict(start=match.start(), end=match.end(), number=match["number"], word=word, total=None, key=None, adj="",
                    modifiers=[], elliptical=False, prefix=prefix)
        if part and part["total"]:
            item["total"] = int(part["total"].replace(",", ""))
        if noun:
            if word and re.match(r"\s*[:=]", after[shift+noun.end():]):
                continue  # Keep the whole label for the following numeric value.
            item["end"] = match.end()+shift+noun.end()
            item["key"] = axis(noun["noun"])
            item["adj"] = noun["adj"].lower()
            item["modifiers"] = predicates(noun["adj"], item["key"] == "features", every=True)
            if re.match(r"degs?|hits?", noun["noun"], re.I) and not {"sig", "notsig"} & set(item["modifiers"]):
                item["modifiers"].append("sig")
        else:
            end = part.end() if part and part["total"] else 0
            if part and word and not part["total"]:
                pronoun = re.match(r"(?:them|which|whom|these|those)\b", after[part.end():], re.I)
                if pronoun:
                    end = part.end() + pronoun.end()
            label = LABEL.search(item["prefix"]) if not word else None
            if not STARTS.match(after[end:]) and not label:
                continue
            item.update(end=match.end()+end, elliptical=True)
        at = item["end"]
        found.append(item)
    for i, item in enumerate(found):
        before = sentence[found[i-1]["end"] if i else 0:item["start"]]
        more = i+1 < len(found)
        after = sentence[item["end"]:found[i+1]["start"] if more else len(sentence)]
        # Normalize the gaps, not the sentence: offsets must still address
        # the caller's original text after a soft line wrap.
        before = re.sub(r"\s+", " ", before)
        after = re.sub(r"\s+", " ", after)
        features = item["key"] in (None, "features")
        item["before"], label = preceding(before[-WINDOW:])
        item["after"] = following(after[:WINDOW], features, more and len(after) <= WINDOW)
        item["per_unit"] = bool(re.match(r"\s+(?:per|in\s+each)\b", after, re.I))
        item["key"] = item["key"] or label
        item["gap"] = before
        if not item["key"]:
            item["key"] = "features" if {"sig", "notsig"} & set(item["after"]+item["before"]) else last
        last = item["key"] or last
    for left, right in zip(found, found[1:]):
        if _COORDINATED.fullmatch(right["gap"]) and not right["elliptical"]:
            if left["before"] and not right["before"] and not right["after"] and not right["modifiers"]:
                right["before"] = left["before"]
            elif right["after"] and not (left["before"] or left["after"] or left["modifiers"]):
                left["after"] = right["after"]
    return found, last


def id_claims(sentence, known):
    """(ids, noun axis, kinds) for each list of ledger IDs in a sentence."""
    groups = []
    for token in re.finditer(r"[^\s,;()\[\]{}'\"`*|]+", sentence):
        word = token[0].rstrip(".:!?")
        parts = [(token.start(), word)]
        if word not in known:
            parts = [(token.start()+m.start(), m[0]) for m in re.finditer(r"[^/&+–-]+", word)]
        for start, key in parts:
            if key not in known:
                continue
            gap = sentence[groups[-1]["end"]:start] if groups else ""
            joined = bool(groups) and re.fullmatch(rf"(?:\s|,|/|&|\+|and\b|or\b|{NOUN})*", gap, re.I)
            noun = re.search(rf"({NOUN})\s*$", sentence[max(0, start-WINDOW):start], re.I)
            # A one-letter or lowercase-word ID needs its noun, or "a" in "a donor" would match sample a.
            if not noun and not (joined and groups[-1]["noun"]) and not (
                    len(key) > 1 and re.search(r"[\dA-Z_]", key)):
                continue
            if joined:
                groups[-1]["ids"].append((key, axis(noun[1]) if noun else groups[-1]["noun"]))
                groups[-1]["end"] = start+len(key)
            else:
                groups.append(dict(start=start, end=start+len(key), noun=axis(noun[1]) if noun else None,
                                   ids=[(key, axis(noun[1]) if noun else None)]))
    for i, group in enumerate(groups):
        before = sentence[groups[i-1]["end"] if i else 0:group["start"]][-WINDOW:]
        more = i+1 < len(groups)
        after = sentence[group["end"]:groups[i+1]["start"] if more else len(sentence)]
        more, after = more and len(after) <= WINDOW, after[:WINDOW]
        kinds = following(after, False, more) or preceding(before)[0]
        listed = re.search(rf"\b{REMOVED}\b(?:\s+\w+){{0,3}}?\s*(?:[:=]|\b(?:were|was|are|is|includ\w+|comprised?)\b)\s*$", before, re.I)
        if listed and not _NEGATION.search(before):
            kinds = ["removed"]
        if not kinds and re.search(rf"\b{REMOVED}\s+{NOUN}\s*$", before, re.I) and not _NEGATION.search(before):
            kinds = ["removed"]
        active = preceding(before)[0]
        if active and kinds and active != kinds and len(group["ids"]) > 1:
            # "We excluded D5, and D4 remained" has two verbs and two subjects.
            yield group["ids"][:-1], active
            yield group["ids"][-1:], kinds
        else:
            yield group["ids"], kinds
