"""Read BrakeCheck JSON on stdin. Only numeric PubMed IDs go to Europe PMC."""
import argparse
import json
import re
import sys
from urllib.parse import urlencode
from urllib.request import urlopen


def collect(report):
    notes = {}

    def add(paper, note):
        if not re.fullmatch(r"PMID:[0-9]+", paper):
            raise ValueError(f"Invalid paper ID {paper!r}")
        notes.setdefault(paper[5:], set()).add("Graph prediction — " + note)

    def route(nodes, papers, role):
        for a, b, paper in zip(nodes, nodes[1:], papers):
            add(paper, f"{role} {a} -> {b}")

    def reviews(record):
        for paper, review in record.get("evidence_notes", {}).items():
            if paper[5:] in notes:
                notes[paper[5:]].add("Evidence review — " + review)

    if "path" in report:
        path = report["path"]
        if path is None:
            return notes
        route(path["hops"], path["papers"], "Shortest path")
        for edge in report["brakes_landing_on_path"]:
            add(edge["paper"], f'{edge["from_gene"]} inhibits {edge["to_gene"]}')
        for loop in report["feedback_loops"]:
            route(loop["return_hops"], loop["return_papers"], "Feedback")
        reviews(report)
    else:
        for claim in report["claims"]:
            role = "Shorter alternative to" if claim["verdict"] == "detour" else "Route for"
            for paper in claim["papers"]:
                add(paper, f'{role} [{claim["verdict"]}] {claim["text"]}')
            reviews(claim)
    return notes


def fetch(ids):
    records = {}
    for i in range(0, len(ids), 40):
        terms = " OR ".join("EXT_ID:" + x for x in ids[i:i+40])
        params = urlencode(dict(query=f"SRC:MED AND ({terms})", format="json",
                                resultType="core", pageSize=40))
        with urlopen("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + params,
                     timeout=20) as response:
            for item in json.load(response)["resultList"]["result"]:
                if item["source"] == "MED":
                    records[item["id"]] = item
    return records


def ris(item, notes):
    info = item.get("journalInfo", {})
    fields = [("TY", "JOUR"), ("TI", item["title"])]
    for author in item.get("authorList", {}).get("author", []):
        name = author.get("collectiveName") or author.get("fullName")
        if author.get("lastName"):
            name = ", ".join(filter(None, [author["lastName"], author.get("firstName")
                                           or author.get("initials")]))
        fields.append(("AU", name))
    pages = item.get("pageInfo", "").split("-", 1)
    fields.extend([("JO", info.get("journal", {}).get("title")), ("PY", item.get("pubYear")),
                   ("VL", info.get("volume")), ("IS", info.get("issue")), ("SP", pages[0]),
                   ("EP", pages[1] if len(pages) == 2 else None), ("DO", item.get("doi")),
                   ("AN", item["id"]), ("DB", "PubMed"),
                   ("UR", f'https://pubmed.ncbi.nlm.nih.gov/{item["id"]}/')])
    fields.extend(("N1", note) for note in sorted(notes))
    return "".join(f"{tag}  - {' '.join(str(value).split())}\n"
                   for tag, value in fields if value) + "ER  - \n"


def render(notes, records, oa, export):
    count = 0
    for pmid, roles in notes.items():
        url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
        item = records.get(pmid)
        if not item or not item.get("title"):
            print(f"Missing metadata for {url}", file=sys.stderr)
            continue
        status = item.get("isOpenAccess")
        if oa and status != "Y":
            continue
        count += 1
        if export:
            print(ris(item, roles))
            continue
        access = {"Y": "open access", "N": "not marked open"}.get(status, "access unknown")
        print(f'{item["title"]} [{access}]')
        print(item.get("authorString", ""), item.get("journalInfo", {}).get("journal", {}).get("title", ""),
              item.get("pubYear", ""))
        print(url)
        if status == "Y":
            print(f"https://europepmc.org/article/MED/{pmid}")
        print(*sorted(roles), sep="\n", end="\n\n")
    print(f"Selected {count} of {len(notes)} unique papers.", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--open-access", action="store_true", help="Europe PMC isOpenAccess=Y only")
    parser.add_argument("--ris", action="store_true", help="Write RIS to stdout")
    args = parser.parse_args()
    try:
        notes = collect(json.load(sys.stdin))
        render(notes, fetch(list(notes)), args.open_access, args.ris)
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(f"Could not load papers ({error}). Check the input and Europe PMC connection.")
