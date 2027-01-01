"""PSICQUIC REST service for MatrixDB.

The EBI PSICQUIC registry lists MatrixDB at
    https://matrixdb.expasy.org/psicquic/webservices/current/search/
This blueprint serves that path, following the PSICQUIC REST specification:

    version                         service version (text)
    formats                         output formats, one per line
    query/<MIQL>                    interactions matching a MIQL query
    interactor/<id>                 shorthand for query/identifier:<id>
    interaction/<id>                shorthand for query/interaction_id:<id>

    ?format=tab25|tab26|tab27|count (default tab25)
    ?firstResult=N                  0-based offset (default 0)
    ?maxResults=N                   page size (default and cap MAX_RESULTS)

One MITAB row is one piece of experimental evidence (an experiment) for one
binary association, as IntAct serves it. Associations that are only
predicted have no experiment and are not served; neither are associations
the build marked valid:false.

MIQL support: fields identifier/id, idA, idB, alias, pubid/pmid, species
(also taxidA, taxidB), detmethod, type, interaction_id, pubauth, source;
bare terms search identifiers and aliases; AND, OR, NOT and parentheses;
"quoted values" and a trailing * wildcard.
"""
import re
import threading

from bson.regex import Regex   # a flag-free regex: Mongo bounds a ^prefix on the index, re.compile's flags stop that
from flask import Blueprint, Response, request, stream_with_context

VERSION = "1.0.0"
FORMATS = ("tab25", "tab26", "tab27", "count")
COLUMNS = {"tab25": 15, "tab26": 36, "tab27": 42}
MAX_RESULTS = 2500

UNIPROT = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-(?:\d+|PRO_\d+))?$")
INTERACTOR_TYPE = {   # MatrixDB biomolecule type -> PSI-MI interactor type
    "protein": "MI:0326", "pfrag": "MI:0326", "multimer": "MI:0314", "gag": "MI:0904",
    "smallmol": "MI:0328", "lipid": "MI:2190", "cat": "MI:0328", "spep": "MI:0327",
}
EXTRA_MI = {"MI:0326": "protein", "MI:0314": "complex", "MI:0904": "polysaccharide",
            "MI:0328": "small molecule", "MI:2190": "lipid", "MI:0327": "peptide",
            "MI:0917": "matrixdb", "MI:1060": "spoke expansion"}
EXPERIMENT_FIELDS = {"pubid", "pmid", "detmethod", "type", "pubauth", "source"}


class MiqlError(ValueError):
    pass


# ----------------------------------------------------------------------------- MIQL

TOKEN = re.compile(r'\s*(?:(\()|(\))|"((?:[^"\\]|\\.)*)"|([^\s()"]+))')


def tokenize(text):
    tokens, pos = [], 0
    text = text.strip()
    while pos < len(text):
        m = TOKEN.match(text, pos)
        if not m or m.end() == pos:
            raise MiqlError(f"cannot read the query at: {text[pos:pos + 20]}")
        pos = m.end()
        if m.group(1):
            tokens.append(("(", None))
        elif m.group(2):
            tokens.append((")", None))
        elif m.group(3) is not None:
            tokens.append(("str", m.group(3).replace('\\"', '"')))
        else:
            word = m.group(4)
            if word in ("AND", "OR", "NOT"):
                tokens.append((word, None))
            elif word.endswith(":") and pos < len(text) and text[pos] == '"':
                q = TOKEN.match(text, pos)
                pos = q.end()
                tokens.append(("str", word + (q.group(3) or "")))
            elif word.endswith(":") and pos < len(text) and text[pos] == '(':
                tokens.append(("field", word[:-1]))
            else:
                tokens.append(("str", word))
    return tokens


def parse(text):
    """MIQL -> tree of ("and"|"or", [..]), ("not", x), ("term", field, value)."""
    tokens = tokenize(text)
    if not tokens:
        raise MiqlError("empty query")
    pos = 0

    def peek():
        return tokens[pos][0] if pos < len(tokens) else None

    def take():
        nonlocal pos
        pos += 1
        return tokens[pos - 1]

    def expr(field=None):
        left = conj(field)
        items = [left]
        while peek() == "OR":
            take()
            items.append(conj(field))
        return items[0] if len(items) == 1 else ("or", items)

    def conj(field):
        items = [unary(field)]
        while peek() not in (None, ")", "OR"):
            if peek() == "AND":
                take()
            items.append(unary(field))   # adjacent terms: AND, as most PSICQUIC services do
        return items[0] if len(items) == 1 else ("and", items)

    def unary(field):
        if peek() == "NOT":
            take()
            return ("not", unary(field))
        kind, value = take() if peek() else (None, None)
        if kind == "(":
            node = expr(field)
            if peek() != ")":
                raise MiqlError("missing )")
            take()
            return node
        if kind == "field":
            if peek() != "(":
                raise MiqlError(f"missing ( after {value}:")
            take()
            if value.lower() not in FIELDS:
                raise MiqlError(f"unknown field {value}")
            node = expr(value.lower())
            if peek() != ")":
                raise MiqlError("missing )")
            take()
            return node
        if kind != "str":
            raise MiqlError("unexpected end of query" if kind is None else f"unexpected {kind}")
        f, v = field, value
        m = re.match(r"^([A-Za-z_]+):(.+)$", value)
        if field is None and m and m.group(1).lower() in FIELDS:
            f, v = m.group(1).lower(), m.group(2)
        return ("term", f, v)

    tree = expr()
    if pos != len(tokens):
        raise MiqlError("unexpected )")
    return tree


FIELDS = {"identifier", "id", "ida", "idb", "alias", "aliasa", "aliasb", "pubid", "pmid", "species",
          "taxida", "taxidb", "detmethod", "type", "interaction_id", "pubauth", "source"}


def strip_db(value):
    """'uniprotkb:P12109' -> 'P12109'; 'psi-mi:"MI:0407"' -> 'MI:0407'; keeps 'MI:0407' and 'CHEBI:1'."""
    if re.match(r"^(MI|CHEBI|EBI|IM|CPX|GO):", value, re.I):
        return value
    m = re.match(r'^[A-Za-z_ -]+:"?(.+?)"?$', value)
    return m.group(1) if m else value


def matcher(value):
    """Case-insensitive exact match, or prefix match for a trailing *."""
    v = value.lower()
    if v.endswith("*"):
        p = v[:-1]
        return lambda s: s is not None and str(s).lower().startswith(p)
    return lambda s: s is not None and str(s).lower() == v


# ----------------------------------------------------------------------------- service

class Psicquic:

    def __init__(self, database_manager):
        self.database_manager = database_manager
        self._lock = threading.Lock()
        self._biomolecules = None
        self._psimi = None
        self._taxa = None
        self._authors = {}
        self._total = None

    def db(self):
        return self.database_manager.get_primary_connection()

    # caches, loaded once per worker ------------------------------------------

    def _load(self):
        with self._lock:
            if self._biomolecules is not None:
                return
            db = self.db()
            self._psimi = {d["id"]: d.get("name", "") for d in db["psimi"].find({}, {"_id": 0, "id": 1, "name": 1})}
            self._taxa, self._taxa_common = {}, {}
            for d in db["ncbiTaxonomy"].find({}, {"_id": 0, "id": 1, "name": 1, "common_name": 1}):
                self._taxa[str(d["id"])] = d.get("name") or d.get("common_name") or ""
                self._taxa_common[str(d["id"])] = d.get("common_name") or ""
            bms = {}
            for d in db["biomolecules"].find({}, {"_id": 0, "id": 1, "type": 1, "names": 1, "species": 1,
                                                  "relations.gene_name": 1, "xrefs.chebi": 1,
                                                  "xrefs.complex_portal": 1, "xrefs.uniprot": 1}):
                names = d.get("names") or {}
                genes = (d.get("relations") or {}).get("gene_name") or []
                genes = [genes] if isinstance(genes, str) else list(genes)
                others = []
                for k in ("common_name", "other_name", "other_names"):
                    v = names.get(k)
                    for o in [v] if isinstance(v, (str, dict)) else list(v or []):
                        if isinstance(o, dict):    # UniProt shape: {"fullName": {"value": ...}}
                            o = (o.get("fullName") or {}).get("value") if isinstance(o.get("fullName"), dict) else None
                        others.append(o)
                xrefs = d.get("xrefs") or {}
                bms[d["id"]] = {
                    "type": d.get("type"),
                    "name": names.get("name") if isinstance(names.get("name"), str) else "",
                    "long": names.get("recommended_name") if isinstance(names.get("recommended_name"), str) else "",
                    "genes": [g for g in genes if isinstance(g, str) and g],
                    "others": [o for o in dict.fromkeys(o for o in others if isinstance(o, str)) if o and o != names.get("name")],
                    "taxid": str(((d.get("species") or {}).get("id")) or "") or None,
                    "xrefs": {k: xrefs[k] for k in ("chebi", "complex_portal", "uniprot") if isinstance(xrefs.get(k), str)},
                }
            self._biomolecules = bms

    def biomolecule(self, bid):
        self._load()
        b = self._biomolecules.get(bid)
        if b is None and "-" in (bid or ""):    # isoforms and chains take their parent's data
            b = self._biomolecules.get(bid.split("-")[0])
        return b or {"type": None, "name": "", "long": "", "genes": [], "others": [], "taxid": None, "xrefs": {}}

    def total(self):
        if self._total is None:
            r = list(self.db()["interactions"].aggregate([
                {"$match": {"valid": {"$ne": False}}},
                {"$project": {"n": {"$add": [{"$size": {"$ifNull": ["$experiments.direct.binary", []]}},
                                             {"$size": {"$ifNull": ["$experiments.direct.spoke_expanded_from", []]}}]}}},
                {"$group": {"_id": None, "n": {"$sum": "$n"}}}]))
            self._total = r[0]["n"] if r else 0
        return self._total

    # candidates: a Mongo filter on interactions from the indexed terms ---------

    def identifier_ids(self, value):
        v = strip_db(value)
        if v.endswith("*"):
            return {"$regex": "^" + re.escape(v[:-1]).replace("\\-", "-")}
        if UNIPROT.match(v) and "-" not in v:
            return {"$in": [v, Regex("^" + v + "-")]}    # a protein includes its isoforms and chains (a plain prefix keeps the index tight)
        self._load()
        ids = {v}
        for bid, b in self._biomolecules.items():      # xrefs: chebi, complex portal, uniprot chain of a pfrag
            if v in b["xrefs"].values():
                ids.add(bid)
        return {"$in": sorted(ids)}

    def alias_ids(self, value):
        self._load()
        m = matcher(strip_db(value))
        return sorted(bid for bid, b in self._biomolecules.items()
                      if m(b["name"]) or m(b["long"]) or any(m(g) for g in b["genes"]) or any(m(o) for o in b["others"]))

    def experiment_ids(self, field, value):
        v = strip_db(value)
        q = {"pmid": v} if field in ("pubid", "pmid") else None
        if q is None:
            return None
        return [d["id"] for d in self.db()["experiments"].find(q, {"_id": 0, "id": 1})]

    def candidates(self, node):
        """A Mongo filter narrowing the interactions to scan, or None for all."""
        kind = node[0]
        if kind == "and":
            parts = [c for c in (self.candidates(n) for n in node[1]) if c is not None]
            return None if not parts else parts[0] if len(parts) == 1 else {"$and": parts}
        if kind == "or":
            parts = [self.candidates(n) for n in node[1]]
            return None if any(p is None for p in parts) else {"$or": parts}
        if kind == "not":
            return None
        _, field, value = node
        if value == "*" and field is None:
            return None
        if field in ("identifier", "id", "ida", "idb"):
            return {"participants": self.identifier_ids(value)}
        if field is None:
            return {"$or": [{"participants": self.identifier_ids(value)},
                            {"participants": {"$in": self.alias_ids(value)}}]}
        if field in ("alias", "aliasa", "aliasb"):
            return {"participants": {"$in": self.alias_ids(value)}}
        if field == "interaction_id":
            v = strip_db(value)
            return {"$or": [{"id": v}, {"experiments.direct.binary": v},
                            {"experiments.direct.spoke_expanded_from": v}]}
        if field in ("pubid", "pmid"):
            ids = self.experiment_ids(field, value)
            return {"$or": [{"experiments.direct.binary": {"$in": ids}},
                            {"experiments.direct.spoke_expanded_from": {"$in": ids}}]}
        return None

    # evaluation of the whole query on one row -------------------------------

    def holds(self, node, row):
        kind = node[0]
        if kind == "and":
            return all(self.holds(n, row) for n in node[1])
        if kind == "or":
            return any(self.holds(n, row) for n in node[1])
        if kind == "not":
            return not self.holds(node[1], row)
        _, field, value = node
        a, b, e, i = row["a"], row["b"], row["experiment"] or {}, row["interaction"]
        if value == "*":
            return True
        v = strip_db(value)
        m = matcher(v)

        def ident(x):
            bm = self.biomolecule(x)
            return m(x) or m(x.split("-")[0]) and "-" not in v or any(m(t) for t in bm["xrefs"].values())

        def alias(x):
            bm = self.biomolecule(x)
            return m(bm["name"]) or m(bm["long"]) or any(m(g) for g in bm["genes"]) or any(m(o) for o in bm["others"])

        if field in ("identifier", "id"):
            return ident(a) or ident(b)
        if field == "ida":
            return ident(a)
        if field == "idb":
            return ident(b)
        if field is None:
            return ident(a) or ident(b) or alias(a) or alias(b)
        if field == "alias":
            return alias(a) or alias(b)
        if field == "aliasa":
            return alias(a)
        if field == "aliasb":
            return alias(b)
        if field in ("species", "taxida", "taxidb"):
            ta, tb = self.biomolecule(a)["taxid"], self.biomolecule(b)["taxid"]
            hit_a = m(ta) or m(self._taxa.get(ta or "")) or m(self._taxa_common.get(ta or ""))
            hit_b = m(tb) or m(self._taxa.get(tb or "")) or m(self._taxa_common.get(tb or ""))
            return hit_a if field == "taxida" else hit_b if field == "taxidb" else hit_a or hit_b
        if field in ("pubid", "pmid"):
            return m(e.get("pmid")) or any(m(x) for x in (e.get("xrefs") or {}).values() if isinstance(x, str))
        if field == "detmethod":
            c = e.get("interaction_detection_method")
            return m(c) or m(self._psimi.get(c))
        if field == "type":
            c = e.get("interaction_type")
            return m(c) or m(self._psimi.get(c))
        if field == "source":
            c = e.get("source")
            return m(c) or m(self._psimi.get(c))
        if field == "interaction_id":
            return m(i["id"]) or m(row["experiment_id"]) or any(m(x) for x in (e.get("xrefs") or {}).values() if isinstance(x, str))
        if field == "pubauth":
            return m(self.first_author(e.get("pmid")))
        raise MiqlError(f"unknown field {field}")

    # rows --------------------------------------------------------------------

    @staticmethod
    def per_interaction(node):
        """True when the query reads no experiment field: it holds for all rows of an interaction or none."""
        if node[0] in ("and", "or"):
            return all(Psicquic.per_interaction(n) for n in node[1])
        if node[0] == "not":
            return Psicquic.per_interaction(node[1])
        return node[1] not in EXPERIMENT_FIELDS and node[1] != "interaction_id"

    def interactions(self, tree):
        """The candidate interactions, in id order, with their experiment references."""
        base = {"valid": {"$ne": False}}
        narrow = self.candidates(tree)
        fields = {"_id": 0, "id": 1, "participants": 1, "score": 1, "experiments.direct": 1}
        coll = self.db()["interactions"]
        if narrow is None:     # everything: walk the id index
            return coll.find(base, fields).sort("id", 1)
        found = list(coll.find({"$and": [base, narrow]}, fields))   # narrowed through the participants index
        found.sort(key=lambda i: i["id"])
        return found

    def whole(self, tree, interaction):
        """For a per-interaction query: does it hold for this interaction's rows?"""
        parts = list(interaction.get("participants") or []) or ["-"]
        row = {"interaction": interaction, "experiment_id": None, "experiment": None, "spoke": False,
               "a": parts[0], "b": parts[-1]}
        return tree == ("term", None, "*") or self.holds(tree, row)

    def rows(self, tree, skip=0):
        """The (interaction, experiment) rows matching the query, in a stable order, after the first skip."""
        self._load()
        db = self.db()
        whole = self.per_interaction(tree)
        batch = []
        for interaction in self.interactions(tree):
            refs = self.refs(interaction)
            if whole:
                if not refs or not self.whole(tree, interaction):
                    continue
                if skip >= len(refs):     # paging: no need to read the experiments of skipped rows
                    skip -= len(refs)
                    continue
            batch.append(interaction)
            if len(batch) == 500:
                for row in self._expand(db, batch, tree, whole):
                    if skip:
                        skip -= 1
                    else:
                        yield row
                batch = []
        for row in self._expand(db, batch, tree, whole):
            if skip:
                skip -= 1
            else:
                yield row

    @staticmethod
    def refs(interaction):
        if "_refs" not in interaction:
            direct = (interaction.get("experiments") or {}).get("direct") or {}
            interaction["_refs"] = [(x, False) for x in direct.get("binary") or []] + \
                                   [(x, True) for x in direct.get("spoke_expanded_from") or []]
        return interaction["_refs"]

    def _expand(self, db, interactions, tree, whole):
        wanted = [x for i in interactions for x, _ in self.refs(i)]
        experiments = {d["id"]: d for d in db["experiments"].find({"id": {"$in": wanted}}, {"_id": 0})} if wanted else {}
        for i in interactions:
            parts = list(i.get("participants") or []) or ["-"]
            a, b = parts[0], parts[-1]
            for eid, spoke in self.refs(i):
                row = {"interaction": i, "experiment_id": eid, "experiment": experiments.get(eid),
                       "spoke": spoke, "a": a, "b": b}
                if whole or self.holds(tree, row):
                    yield row

    def count(self, tree):
        if tree == ("term", None, "*"):
            return self.total()
        self._load()
        if self.per_interaction(tree):
            return sum(len(self.refs(i)) for i in self.interactions(tree) if self.whole(tree, i))
        return sum(1 for _ in self.rows(tree))

    # MITAB -------------------------------------------------------------------

    def first_author(self, pmid):
        if not pmid:
            return None
        if pmid not in self._authors:
            p = self.db()["publications"].find_one({"id": pmid}, {"_id": 0, "authors": {"$slice": 1}, "pubdate": 1})
            if p and p.get("authors"):
                year = re.search(r"\d{4}", p.get("pubdate") or "")
                self._authors[pmid] = f"{p['authors'][0]} et al." + (f" ({year.group(0)})" if year else "")
            else:
                self._authors[pmid] = None
            if len(self._authors) > 50000:
                self._authors.clear()
        return self._authors[pmid]

    def mi(self, code):
        if not code or code in ("-", "-1"):
            return "-"
        return f'psi-mi:"{code}"({self._psimi.get(code) or EXTRA_MI.get(code, "")})'

    @staticmethod
    def q(value):
        value = str(value)
        if re.search(r'[|\t:()"]', value):
            return '"' + value.replace('"', '\\"') + '"'
        return value

    def ids(self, bid):
        b = self.biomolecule(bid)
        if UNIPROT.match(bid):
            return f"uniprotkb:{bid}", "-"
        if bid.upper().startswith("CHEBI:"):
            return f"chebi:{self.q(bid)}", "-"
        alt = []
        if "chebi" in b["xrefs"]:
            alt.append(f"chebi:{self.q(b['xrefs']['chebi'])}")
        if "complex_portal" in b["xrefs"]:
            alt.append(f"complex portal:{b['xrefs']['complex_portal']}")
        if "uniprot" in b["xrefs"]:
            alt.append(f"uniprotkb:{b['xrefs']['uniprot']}")
        return f"matrixdb:{bid}", "|".join(alt) or "-"

    def aliases(self, bid):
        b = self.biomolecule(bid)
        db = "uniprotkb" if UNIPROT.match(bid) else "matrixdb"
        out = [f"{db}:{self.q(g)}(gene name)" for g in b["genes"]]
        if b["name"]:
            out.append(f"{db}:{self.q(b['name'])}(display_short)")
        if b["long"]:
            out.append(f"{db}:{self.q(b['long'])}(display_long)")
        return "|".join(out) or "-"

    def taxid(self, bid):
        t = self.biomolecule(bid)["taxid"]
        if not t:
            return "-"
        name = self._taxa.get(t)
        return f"taxid:{t}({self.q(name)})" if name else f"taxid:{t}"

    def participant(self, experiment, bid, other=None):
        """The experiment's entry for this participant (by id, then by parent accession)."""
        entries = (experiment or {}).get("participants") or []
        key = lambda p: p.get("id") or p.get("biomolecule")
        for p in entries:
            if key(p) == bid and p is not other:
                return p
        base = bid.split("-")[0]
        for p in entries:
            if (key(p) or "").split("-")[0] == base and p is not other:
                return p
        return {}

    @staticmethod
    def features(p):
        fs = [f"{Psicquic.q(f.get('feature_name'))}:{Psicquic.q(f.get('featur_value') or f.get('feature_value') or '?-?')}"
              for f in p.get("features") or [] if isinstance(f, dict) and f.get("feature_name")]
        return "|".join(fs) or "-"

    def mitab(self, row, fmt):
        i, e, a, b = row["interaction"], row["experiment"] or {}, row["a"], row["b"]
        pa = self.participant(e, a)
        pb = self.participant(e, b, other=pa if a == b else None)
        id_a, alt_a = self.ids(a)
        id_b, alt_b = self.ids(b)
        pubs = []
        if e.get("pmid"):
            pubs.append(f"pubmed:{e['pmid']}")
        xrefs = e.get("xrefs") or {}
        if isinstance(xrefs.get("imex"), str):
            pubs.append(f"imex:{xrefs['imex']}")
        ints = [f"matrixdb:{row['experiment_id']}"]
        for db_name in ("intact", "imex"):
            if isinstance(xrefs.get(db_name), str):
                ints.append(f"{db_name}:{xrefs[db_name]}")
        score = f"miscore:{i['score']}" if i.get("score") is not None else "-"
        cols = [id_a, id_b, alt_a, alt_b, self.aliases(a), self.aliases(b),
                self.mi(e.get("interaction_detection_method")), (self.first_author(e.get("pmid")) or "-").replace("|", " "),
                "|".join(pubs) or "-", self.taxid(a), self.taxid(b),
                self.mi(e.get("interaction_type")), self.mi(e.get("source") or "MI:0917"), "|".join(ints), score]
        if fmt in ("tab26", "tab27"):
            def itype(p, bid):
                return self.mi(p.get("type") or INTERACTOR_TYPE.get(self.biomolecule(bid)["type"]))
            notes = []
            for n in e.get("annotations") or []:
                if isinstance(n, dict) and n.get("feature_name"):
                    notes.append(f"{self.q(n['feature_name'])}:{self.q(n.get('featur_value') or n.get('feature_value') or '')}")
            if e.get("comment"):
                notes.append(f"comment:{self.q(e['comment'])}")
            figure = (e.get("features") or {}).get("figure") if isinstance(e.get("features"), dict) else None
            if figure:
                notes.append(f"figure legend:{self.q(', '.join(figure) if isinstance(figure, list) else figure)}")
            hosts = [h for h in e.get("host_organisms") or [] if h not in (None, "-")]
            host = "|".join(dict.fromkeys(("taxid:-1(in vitro)" if h == "-1" else f"taxid:{h}") for h in hosts)) or "-"
            cols += ["psi-mi:\"MI:1060\"(spoke expansion)" if row["spoke"] else "-",
                     self.mi(pa.get("biological_role")), self.mi(pb.get("biological_role")),
                     self.mi(pa.get("experimental_role")), self.mi(pb.get("experimental_role")),
                     itype(pa, a), itype(pb, b),
                     "-", "-", "-", "-", "-", "|".join(notes) or "-", host,
                     e.get("parameters") if e.get("parameters") not in (None, "", "-") else "-",
                     (e.get("creation_date") or "-"), (e.get("update_date") or "-"),
                     "-", "-", "-", "false"]
        if fmt == "tab27":
            def stoich(p):
                s = p.get("stoichiometry")
                return str(s) if s not in (None, "", "-") else "-"
            cols += [self.features(pa), self.features(pb), stoich(pa), stoich(pb),
                     self.mi(pa.get("identification_method") or pa.get("participant_detection_method")),
                     self.mi(pb.get("identification_method") or pb.get("participant_detection_method"))]
        return "\t".join(str(c).replace("\t", " ").replace("\n", " ") or "-" for c in cols)


def create_blueprint(database_manager):
    bp = Blueprint("psicquic", __name__, url_prefix="/psicquic/webservices/current/search")
    service = Psicquic(database_manager)

    def text(body, status=200):
        return Response(body, status=status, mimetype="text/plain")

    def run(miql):
        fmt = (request.args.get("format") or "tab25").lower()
        if fmt not in FORMATS:
            return text(f"Format not supported: {fmt}. Supported: {', '.join(FORMATS)}\n", 406)
        try:
            first = int(request.args.get("firstResult", 0))
            size = int(request.args.get("maxResults", MAX_RESULTS))
        except ValueError:
            return text("firstResult and maxResults must be integers\n", 400)
        if first < 0 or size < 0:
            return text("firstResult and maxResults must be positive\n", 400)
        size = min(size, MAX_RESULTS)
        try:
            service._load()       # before streaming, so a failure is a 500 and not an empty 200
            tree = parse(miql)
            if fmt == "count":
                return text(f"{service.count(tree)}\n")
            rows = service.rows(tree, skip=first)
        except MiqlError as err:
            return text(f"Invalid MIQL query: {err}\n", 400)

        def generate():
            sent = 0
            for row in rows:
                if sent >= size:
                    break
                yield service.mitab(row, fmt) + "\n"
                sent += 1
        return Response(stream_with_context(generate()), mimetype="text/plain")

    @bp.route("/version", methods=["GET"])
    def version():
        return text(VERSION + "\n")

    @bp.route("/formats", methods=["GET"])
    def formats():
        return text("\n".join(FORMATS) + "\n")

    @bp.route("/", methods=["GET"])
    def index():
        return text("MatrixDB PSICQUIC REST service. Use query/<MIQL>, interactor/<id>, interaction/<id>, "
                    "version or formats; parameters format (" + ", ".join(FORMATS) + "), firstResult, maxResults "
                    f"(at most {MAX_RESULTS}).\n")

    @bp.route("/query/<path:miql>", methods=["GET"])
    def query(miql):
        return run(miql)

    @bp.route("/interactor/<path:identifier>", methods=["GET"])
    def interactor(identifier):
        return run(f'identifier:"{identifier}"')

    @bp.route("/interaction/<path:identifier>", methods=["GET"])
    def interaction(identifier):
        return run(f'interaction_id:"{identifier}"')

    return bp, service
