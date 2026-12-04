#!/usr/bin/env bash
#
# Download the three pipeline inputs into raw_data/ under the filenames that
# nextflow.config and main.nf expect:
#
#   DYRK1B_AZ191_complex.pdb   RCSB PDB entry 8C2Z (DYRK1B-AZ191 complex)
#   AZ191.sdf                  PubChem CID 72716071, computed 3D conformer
#   DYRK1B_mutations.tsv       GDC somatic mutations in DYRK1B
#
# Existing files are kept, not overwritten: the published results come from one
# particular GDC export, and that export is reproducible only as long as the
# file stays put (the GDC ranking shifts as the database grows). Pass --force to
# re-download anyway.
#
# Usage:
#   bash bin/fetch_data.sh [--force] [--raw-dir DIR]
#
set -euo pipefail

PDB_ID="8C2Z"
PUBCHEM_CID="72716071"
GENE="DYRK1B"
LIGAND_RESNAME="QS0"   # must match params.ligand_resname in nextflow.config

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW_DIR="${RAW_DIR:-${REPO_ROOT}/raw_data}"
FORCE=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --force)   FORCE=1; shift ;;
        --raw-dir) RAW_DIR="$2"; shift 2 ;;
        -h|--help) sed -n '2,20p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) echo "Unknown option: $1 (try --help)" >&2; exit 2 ;;
    esac
done

command -v curl >/dev/null || { echo "curl is required but not installed." >&2; exit 1; }

PYTHON="$(command -v python3 || command -v python || true)"

mkdir -p "${RAW_DIR}"

info()  { printf '  %s\n' "$*"; }
warn()  { printf '  warning: %s\n' "$*" >&2; }

# Returns 1 when the file is already in place and --force was not given.
needs_download() {
    local target="$1"
    if [[ -s "${target}" && ${FORCE} -eq 0 ]]; then
        info "$(basename "${target}") already present, kept (use --force to replace it)"
        return 1
    fi
    return 0
}

# Downloads to a temporary file and only moves it into place once the content
# has been checked, so a failed or truncated transfer cannot leave a file that
# looks like a valid input.
download() {
    local url="$1" target="$2" validator="$3"
    local tmp
    tmp="$(mktemp "${target}.part.XXXXXX")"
    # shellcheck disable=SC2064
    trap "rm -f '${tmp}'" RETURN

    if ! curl --fail --location --silent --show-error \
              --retry 3 --retry-delay 2 --max-time 300 \
              --output "${tmp}" "${url}"; then
        echo "  download failed: ${url}" >&2
        return 1
    fi

    if ! "${validator}" "${tmp}"; then
        return 1
    fi

    chmod 644 "${tmp}"   # mktemp creates 600; these are public data files
    mv "${tmp}" "${target}"
    info "$(basename "${target}") written ($(wc -c <"${target}" | tr -d ' ') bytes)"
}

check_pdb() {
    local file="$1"
    if ! grep -q '^ATOM' "${file}"; then
        echo "  ${PDB_ID}: no ATOM records in the downloaded file; not saved." >&2
        return 1
    fi
    grep -qi "${PDB_ID}" "${file}" || warn "the PDB header does not mention ${PDB_ID}"
    grep -q "${LIGAND_RESNAME}" "${file}" ||
        warn "residue ${LIGAND_RESNAME} not found; REDOCK_VALIDATION and DOCKING_GNINA read the crystallographic ligand from this file"
}

check_sdf() {
    local file="$1"
    if ! grep -q '\$\$\$\$' "${file}"; then
        echo "  CID ${PUBCHEM_CID}: the file has no SDF record terminator; not saved." >&2
        return 1
    fi
    grep -q "${PUBCHEM_CID}" "${file}" || warn "the SDF does not carry CID ${PUBCHEM_CID}"
    grep -q 'PUBCHEM_CONFORMER' "${file}" ||
        warn "this looks like a 2D record rather than the computed 3D conformer"
}

gdc_manual_instructions() {
    cat >&2 <<EOF

  The mutation table could not be downloaded. Get it by hand instead:

    1. Open https://portal.gdc.cancer.gov/ and search for the gene ${GENE}.
    2. Open its gene summary page and go to the Mutations table.
    3. Export that table as TSV (the download button above the table).
    4. Save it as ${RAW_DIR}/${GENE}_mutations.tsv

  It must keep the GDC column names, which bin/filter_mutations.py reads
  directly: consequence, protein_change, num_ssm_affected_cases.
EOF
}

echo "Downloading pipeline inputs into ${RAW_DIR}"

# Each input is attempted even if an earlier one failed, so one source being
# down does not hide the state of the other two.
failed=0

echo
echo "1/3  ${GENE}-AZ191 complex - RCSB PDB ${PDB_ID}"
if needs_download "${RAW_DIR}/${GENE}_AZ191_complex.pdb"; then
    download "https://files.rcsb.org/download/${PDB_ID}.pdb" \
             "${RAW_DIR}/${GENE}_AZ191_complex.pdb" check_pdb || failed=1
fi

echo
echo "2/3  AZ191 ligand - PubChem CID ${PUBCHEM_CID}, 3D conformer"
if needs_download "${RAW_DIR}/AZ191.sdf"; then
    download "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/${PUBCHEM_CID}/SDF?record_type=3d" \
             "${RAW_DIR}/AZ191.sdf" check_sdf || failed=1
fi

echo
echo "3/3  ${GENE} somatic mutations - GDC"
if needs_download "${RAW_DIR}/${GENE}_mutations.tsv"; then
    if [[ -z "${PYTHON}" ]]; then
        warn "python3 not found, so the GDC table cannot be rebuilt here"
        gdc_manual_instructions
        failed=1
    else
        tmp_tsv="$(mktemp "${RAW_DIR}/${GENE}_mutations.tsv.part.XXXXXX")"
        if "${PYTHON}" "${REPO_ROOT}/bin/fetch_gdc_mutations.py" \
                --gene "${GENE}" --output "${tmp_tsv}"; then
            chmod 644 "${tmp_tsv}"
            mv "${tmp_tsv}" "${RAW_DIR}/${GENE}_mutations.tsv"
            info "${GENE}_mutations.tsv written ($(( $(wc -l <"${RAW_DIR}/${GENE}_mutations.tsv") - 1 )) mutations)"
        else
            rm -f "${tmp_tsv}"
            gdc_manual_instructions
            failed=1
        fi
    fi
fi

echo
echo "Inputs in ${RAW_DIR}:"
for name in "${GENE}_AZ191_complex.pdb" "AZ191.sdf" "${GENE}_mutations.tsv"; do
    if [[ -s "${RAW_DIR}/${name}" ]]; then
        info "${name}  ($(wc -c <"${RAW_DIR}/${name}" | tr -d ' ') bytes)"
    else
        warn "${name} is missing"
        failed=1
    fi
done

if [[ ${failed} -ne 0 ]]; then
    echo
    echo "Some inputs are missing; the pipeline cannot run yet." >&2
    exit 1
fi

cat <<EOF

All three inputs are in place. The mutation table is a live export: the
variants selected by FILTER_MUTATIONS are the most recurrent ones at download
time, so a fresh export may rank them differently from the set reported in the
README.
EOF
