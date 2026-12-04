#!/usr/bin/env python3
"""
Rebuild the DYRK1B somatic mutation table from the GDC API.

Writes a TSV with the column names that `filter_mutations.py` reads
(`ssm_id`, `protein_change`, `consequence`, `num_ssm_affected_cases`,
`sift_impact`, `polyphen_impact`), i.e. the same layout as a mutations
table exported by hand from the GDC Data Portal.

Standard library only, so it runs before the Conda environment exists.

Two requests carry the work:

  POST /ssms             -> one row per simple somatic mutation in the gene,
                            with its canonical-transcript consequence.
  POST /ssm_occurrences  -> every (mutation, case) pair in the gene; the number
                            of distinct cases per mutation is what the portal
                            shows as "# Affected Cases Across the GDC".

The per-mutation case count has no field of its own in the API, which is why
it is aggregated here rather than requested directly.

Usage:
    fetch_gdc_mutations.py -o raw_data/DYRK1B_mutations.tsv [--gene DYRK1B]
"""
import argparse
import csv
import json
import sys
import urllib.error
import urllib.request
from collections import defaultdict

API = "https://api.gdc.cancer.gov"
PAGE_SIZE = 1000
TIMEOUT = 60

# Requested only if `/ssms/_mapping` confirms they exist, so that a field
# renamed upstream degrades to an empty column instead of a failed request.
OPTIONAL_SSM_FIELDS = [
    "consequence.transcript.annotation.sift_impact",
    "consequence.transcript.annotation.polyphen_impact",
]
REQUIRED_SSM_FIELDS = [
    "ssm_id",
    "consequence.transcript.aa_change",
    "consequence.transcript.consequence_type",
    "consequence.transcript.is_canonical",
    "consequence.transcript.gene.symbol",
]


def post(endpoint, payload):
    """POST a JSON body to the GDC API and return the decoded response."""
    request = urllib.request.Request(
        f"{API}/{endpoint}",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
            return json.load(response)
    except urllib.error.HTTPError as error:
        body = error.read().decode(errors="replace")[:400]
        raise SystemExit(
            f"GDC API error on /{endpoint}: HTTP {error.code}\n{body}"
        ) from error
    except urllib.error.URLError as error:
        raise SystemExit(
            f"Could not reach {API}/{endpoint}: {error.reason}"
        ) from error


def paginate(endpoint, filters, fields):
    """Yield every hit for a query, following the API's pagination."""
    offset = 0
    while True:
        payload = {
            "filters": filters,
            "fields": ",".join(fields),
            "format": "JSON",
            "size": PAGE_SIZE,
            "from": offset,
        }
        data = post(endpoint, payload).get("data", {})
        hits = data.get("hits", [])
        yield from hits
        pagination = data.get("pagination", {})
        total = pagination.get("total", len(hits))
        offset += len(hits)
        if not hits or offset >= total:
            break


def available_ssm_fields():
    """Field names the /ssms endpoint currently exposes."""
    try:
        with urllib.request.urlopen(f"{API}/ssms/_mapping", timeout=TIMEOUT) as response:
            mapping = json.load(response)
    except (urllib.error.URLError, json.JSONDecodeError):
        return None
    return set(mapping.get("fields") or mapping.get("_mapping", {}).keys())


def gene_filter(field, gene):
    return {"op": "in", "content": {"field": field, "value": [gene]}}


def pick_consequence(hit, gene):
    """
    The consequence to report for one mutation.

    A mutation carries one consequence per annotated transcript. The portal
    shows the canonical transcript of the gene, so that one is preferred and
    any other transcript of the same gene is the fallback.
    """
    candidates = []
    for consequence in hit.get("consequence") or []:
        transcript = consequence.get("transcript") or {}
        symbol = (transcript.get("gene") or {}).get("symbol")
        if symbol and symbol.upper() != gene.upper():
            continue
        candidates.append(transcript)
    if not candidates:
        return None
    for transcript in candidates:
        if transcript.get("is_canonical"):
            return transcript
    return candidates[0]


def protein_change(gene, aa_change):
    """
    Format a residue change the way the GDC portal export does: "DYRK1B E112K".

    The portal prefixes the gene symbol and writes the substitution bare, with
    no "p.", so any prefix the API supplies is dropped here. A table rebuilt by
    this script and one exported by hand then carry identical labels, which is
    what ends up in filtered_mutations.csv and in the figures.
    """
    change = (aa_change or "").strip()
    if not change:
        return ""
    if change.startswith("p."):
        change = change[2:]
    return f"{gene} {change}"


def collect(gene):
    """Build one row per mutation of the gene, with its affected-case count."""
    fields = list(REQUIRED_SSM_FIELDS)
    mapping = available_ssm_fields()
    for field in OPTIONAL_SSM_FIELDS:
        if mapping is None or field in mapping:
            fields.append(field)

    rows = {}
    for hit in paginate(
        "ssms", gene_filter("consequence.transcript.gene.symbol", gene), fields
    ):
        transcript = pick_consequence(hit, gene)
        if transcript is None:
            continue
        annotation = transcript.get("annotation") or {}
        rows[hit["ssm_id"]] = {
            "ssm_id": hit["ssm_id"],
            "protein_change": protein_change(gene, transcript.get("aa_change")),
            "consequence": transcript.get("consequence_type") or "",
            "num_ssm_affected_cases": 0,
            "sift_impact": annotation.get("sift_impact") or "",
            "polyphen_impact": annotation.get("polyphen_impact") or "",
        }

    cases = defaultdict(set)
    for hit in paginate(
        "ssm_occurrences",
        gene_filter("ssm.consequence.transcript.gene.symbol", gene),
        ["ssm.ssm_id", "case.case_id"],
    ):
        ssm_id = (hit.get("ssm") or {}).get("ssm_id")
        case_id = (hit.get("case") or {}).get("case_id")
        if ssm_id and case_id:
            cases[ssm_id].add(case_id)

    for ssm_id, case_ids in cases.items():
        if ssm_id in rows:
            rows[ssm_id]["num_ssm_affected_cases"] = len(case_ids)

    return sorted(
        rows.values(),
        key=lambda row: (-row["num_ssm_affected_cases"], row["protein_change"]),
    )


def main():
    parser = argparse.ArgumentParser(
        description="Rebuild the GDC somatic mutation table for one gene."
    )
    parser.add_argument("-o", "--output", required=True, help="Output TSV path")
    parser.add_argument("--gene", default="DYRK1B", help="Gene symbol (default: DYRK1B)")
    args = parser.parse_args()

    rows = collect(args.gene)
    if not rows:
        raise SystemExit(
            f"The GDC returned no mutations for {args.gene}. Nothing was written."
        )

    header = [
        "ssm_id",
        "protein_change",
        "consequence",
        "num_ssm_affected_cases",
        "sift_impact",
        "polyphen_impact",
    ]
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    missense = sum(1 for row in rows if "missense" in row["consequence"].lower())
    # The caller writes to a temporary path and reports the final location,
    # so naming a path here would only ever name the wrong one.
    print(f"{args.gene}: {len(rows)} mutations ({missense} missense)", file=sys.stderr)


if __name__ == "__main__":
    main()
