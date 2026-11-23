#!/usr/bin/env bash
# sets the GitHub description and topics; run it by hand after a push, run_all.sh does not
set -euo pipefail
REPO="${1:-}"
ARGS=()
if [[ -n "$REPO" ]]; then ARGS=("$REPO"); fi
DESCRIPTION="A pre-registered reanalysis of the MetaboLights MTBLS9264 stool metabolomics of people living with HIV and healthy controls, processed from the raw Orbitrap spectra with MassCube one file at a time within a 10 GB disk budget, with an antiretroviral positive control, QC-based filtering and limma tests."
TOPICS=(metabolomics untargeted-metabolomics lc-ms masscube hiv stool-metabolomics metabolights
        reproducibility pre-registration limma kegg-pathways quality-control
        thermorawfileparser orbitrap bioinformatics r python)
gh repo edit "${ARGS[@]+"${ARGS[@]}"}" --description "$DESCRIPTION"
for t in "${TOPICS[@]}"; do
    gh repo edit "${ARGS[@]+"${ARGS[@]}"}" --add-topic "$t"
done
echo "description and ${#TOPICS[@]} topics set"
