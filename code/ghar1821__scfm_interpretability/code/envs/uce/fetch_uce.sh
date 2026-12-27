#!/bin/bash
# Clone UCE at a pinned commit and download its model files into it (about 15GB).
#
#   bash envs/uce/fetch_uce.sh <dest_dir>
#
# Gadi: /g/data/gz33/beyond_gene_ontology/data/UCE, on a login node or in a copyq job (compute nodes have no internet).
# Mac:  <repo>/data/UCE, which the tests use.
#
# UCE reads ./model_files/... relative to the working directory, including at import time.
# So anything that imports UCE must run with cwd=<dest_dir> and <dest_dir> on PYTHONPATH.
#
# The files come from ndownloader.figshare.com, because figshare.com/ndownloader (the URL UCE uses)
# answers scripts with an empty challenge page that curl reports as success.
# Every file is checked against the md5 that figshare publishes, and files already present are skipped.

set -euo pipefail

: "${1:?usage: bash envs/uce/fetch_uce.sh <dest_dir>}"
DEST="$1"

# snap-stanford/UCE main as of 2026-07-08; MIT license.
UCE_COMMIT="9c416007be15ad6753dc84af4468c1dc10421ab9"

if [[ ! -d "${DEST}/.git" ]]; then
    git clone https://github.com/snap-stanford/UCE.git "${DEST}"
fi
git -C "${DEST}" fetch --quiet origin
git -C "${DEST}" checkout --quiet "${UCE_COMMIT}"
echo "UCE checkout: ${DEST} @ $(git -C "${DEST}" rev-parse HEAD)"

MODEL_FILES="${DEST}/model_files"
mkdir -p "${MODEL_FILES}"

# md5 of a file; md5sum on Linux, md5 on macOS.
file_md5() {
    if command -v md5sum >/dev/null 2>&1; then
        md5sum "$1" | cut -d' ' -f1
    else
        md5 -q "$1"
    fi
}

# Download one figshare file unless it is already there with the right md5.
# Downloads go to a .part file first, so a killed transfer is never mistaken
# for a finished one.
fetch() {
    local file_id=$1
    local expected_md5=$2
    local target=$3
    if [[ -s "${target}" && "$(file_md5 "${target}")" == "${expected_md5}" ]]; then
        echo "  have ${target}"
        return
    fi
    echo "  downloading ${target} (figshare ${file_id}) ..."
    curl -L --fail --retry 3 --progress-bar -o "${target}.part" \
        "https://ndownloader.figshare.com/files/${file_id}"
    local actual_md5
    actual_md5="$(file_md5 "${target}.part")"
    if [[ "${actual_md5}" != "${expected_md5}" ]]; then
        echo "error: ${target} md5 ${actual_md5}, expected ${expected_md5}" >&2
        exit 1
    fi
    mv "${target}.part" "${target}"
}

fetch 42706558 42a9b5871b1ed955fd05414b3ab89081 "${MODEL_FILES}/species_chrom.csv"
fetch 42706555 ddf9143508857e62607f323b338ff383 "${MODEL_FILES}/species_offsets.pkl"
fetch 42706585 3523ea431c403f95701b6eeb0c30b997 "${MODEL_FILES}/all_tokens.torch"
fetch 42706576 3e2f59d6da6eaa5396aa297edfcec08f "${MODEL_FILES}/4layer_model.torch"
fetch 43423236 eed62d4fe51873c87bcf9660faa07707 "${MODEL_FILES}/33l_8ep_1024t_1280.torch"

if [[ ! -d "${MODEL_FILES}/protein_embeddings" ]]; then
    fetch 42715213 6756d7fa8348e0f70b5e5b11e324f023 "${MODEL_FILES}/protein_embeddings.tar.gz"
    tar -xzf "${MODEL_FILES}/protein_embeddings.tar.gz" -C "${MODEL_FILES}"
    rm "${MODEL_FILES}/protein_embeddings.tar.gz"
fi

echo "Done. Model files in ${MODEL_FILES}:"
ls -la "${MODEL_FILES}"
