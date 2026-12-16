
#!/bin/bash

# ======================================================================
# INPUT
# ======================================================================

file_energie="$1"
sim="$2"
CT="$3"
PTV="$4"
MARKER="$5"

if [[ "$#" -lt 5 ]]; then
    echo "Uso: $0 <config_file> <sim_id> <CT> <PTV> <MARKER> [ROI1 ROI2 ...] [-nom]"
    exit 1
fi

shift 5

# ======================================================================
# FLAG
# ======================================================================

NOM_MODE=0
ROIs=()

for arg in "$@"; do
    if [[ "$arg" == "-nom" ]]; then
        NOM_MODE=1
    else
        ROIs+=("$arg")
    fi
done

# ======================================================================
# PARAMETRI VIEWER
# ======================================================================

VIEWER="starter_kit/viewer_zoom_isodose.py"

DOSE_REF=1
ISO_LEVELS="0.25 0.50 0.60 0.70 0.80 0.90 0.95 1.00 1.05 1.07 1.10"
DOSE_ALPHA=0.35

# ======================================================================
# LETTURA ENERGIE
# ======================================================================

riga_energia=$(grep "^ENERGY:" "setup.out" | head -n 1)
valori_energia="${riga_energia#ENERGY: }"

# Rimuove eventuali ritorni a capo Windows
valori_energia=$(echo "$valori_energia" | tr -d '\r')

read -ra energies <<< "$valori_energia"

if [[ ${#energies[@]} -eq 0 ]]; then
    echo "Errore: Nessuna energia trovata in setup.out."
    exit 1
fi

echo "Energie trovate: ${energies[@]}"

# ======================================================================
# COSTRUZIONE LISTA ROI
# ======================================================================

ALL_ROI_PATHS=("$PTV")
ALL_ROI_LABELS=("PTV")

if [[ -f "$MARKER" ]]; then
    ALL_ROI_PATHS+=("$MARKER")
    ALL_ROI_LABELS+=("Marker")
fi

for roi in "${ROIs[@]}"; do

    name="${roi##*/}"
    name="${name%.mhd}"

    if [[ -f "$roi" ]]; then
        ALL_ROI_PATHS+=("$roi")
        ALL_ROI_LABELS+=("$name")

    elif [[ -f "imgs/${name}.mhd" ]]; then
        ALL_ROI_PATHS+=("imgs/${name}.mhd")
        ALL_ROI_LABELS+=("$name")

    elif [[ -f "${name}.mhd" ]]; then
        ALL_ROI_PATHS+=("${name}.mhd")
        ALL_ROI_LABELS+=("$name")

    else
        echo "Attenzione: ROI non trovata: $roi"
    fi

done

# ======================================================================
# FUNZIONE: RICERCA CARTELLA SIMULAZIONE
# ======================================================================

find_sim_folder() {

    local E="$1"
    local variant="$2"
    local suffix=""

    case "$variant" in

        nominal)
            suffix=""
            ;;

        minus)
            suffix="_minus5mm"
            ;;

        plus)
            suffix="_plus5mm"
            ;;

        *)
            echo "Configurazione non riconosciuta: $variant" >&2
            return 1
            ;;

    esac

    local folder="AUTO_sim${E}MeV_${sim}${suffix}"

    if [[ -d "$folder" ]]; then
        echo "$folder"
        return 0
    else
        echo "Attenzione: cartella $folder non trovata." >&2
        return 1
    fi
}

# ======================================================================
# FUNZIONE: APERTURA VIEWER
# ======================================================================

launch_viewer() {

    local E="$1"
    local folder="$2"
    local variant="$3"
    local mode="$4"

    local DOSE_FILE
    local TITLE
    local LOG

    DOSE_FILE=$(find "$folder" -maxdepth 1 -type f \
        -name "DOSE_${E}MeV_*pulses_${mode}_FINAL_isodose.mhd" \
        | head -n 1)

    if [[ -z "$DOSE_FILE" ]]; then
        echo "Attenzione: mappa ${mode} non trovata in ${folder}."
        return 1
    fi

    TITLE="Dose_${mode}_${E}_MeV_${variant}"
    LOG="trash_viewer_${mode,,}_${E}_${variant}.out"

    echo "Apertura ${TITLE}"
    echo "File: ${DOSE_FILE}"

    nohup python3 "$VIEWER" \
        --ct "$CT" \
        --roi "${ALL_ROI_PATHS[@]}" \
        --labels "${ALL_ROI_LABELS[@]}" \
        --dose "$DOSE_FILE" \
        --dose-reference "$DOSE_REF" \
        --dose-mode tps \
        --dose-alpha "$DOSE_ALPHA" \
        --isodose-levels $ISO_LEVELS \
        --title "$TITLE" > "$LOG" 2>&1 &

}

# ======================================================================
# VISUALIZZAZIONE MAPPE FINALI
# ======================================================================

echo ""
echo "=========================================="
echo "Avvio visualizzazione mappe finali"
echo "Simulazione: ${sim}"
echo "Modalità -nom: ${NOM_MODE}"
echo "=========================================="

for E in "${energies[@]}"; do

    echo ""
    echo "------------------------------------------"
    echo "ENERGIA: ${E} MeV"
    echo "------------------------------------------"

    if [[ "$NOM_MODE" -eq 0 ]]; then

        # --------------------------------------------------------------
        # MODALITÀ NORMALE: SOLO NOMINALE
        # --------------------------------------------------------------

        folder=$(find_sim_folder "$E" "nominal") || continue

        launch_viewer "$E" "$folder" "nominal" "CONV"
        launch_viewer "$E" "$folder" "nominal" "FLASH"

    else

        # --------------------------------------------------------------
        # MODALITÀ -nom: NOMINALE + MINUS + PLUS
        # --------------------------------------------------------------

        for variant in nominal minus plus; do

            folder=$(find_sim_folder "$E" "$variant") || continue

            echo ""
            echo "Configurazione: ${variant}"
            echo "Cartella: ${folder}"

            launch_viewer "$E" "$folder" "$variant" "CONV"
            launch_viewer "$E" "$folder" "$variant" "FLASH"

        done

    fi

done

# ======================================================================

echo ""
echo "=========================================="
echo "Enjoy! Le finestre si stanno aprendo in background."
echo "=========================================="
