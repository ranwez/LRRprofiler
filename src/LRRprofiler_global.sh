#!/bin/bash
#========================================================
# PROJET : LRRprofiler
# SCRIPT : LRRprofiler_global.sh
# AUTHOR : Celine Gottin
#========================================================
# DESCRIPTION :
# ARGUMENTS : o --in_proteome : Path of proteome file in fasta format
#             o --name : project name for outputfile identification
#             o --dev : if given, run in dev mode (conserve all temporary files for debug)
#             o --nobuild : disable profile refinement; use precomputed and imported HMM profiles
#             o --rlk_profile : external LRR-RLK HMM profile; disables RLK refinement
#             o --nlr_profile : external LRR-NLR HMM profile; disables NLR refinement
#             o --max : disable HMMER heuristic acceleration filters
#             o --refine_only : stop after profile refinement (steps 0 and 1)
# DEPENDENCIES : o iTAK v 1.7
#                o HMMER v 3.1b2
#                o MAFFT v7.271
#                o TMHMM 2.0a
#========================================================


#========================================================
#                Environment & variables
#========================================================

# on error exit flag : set -e
set -o errexit

# error if a var is unset : set -u
set -o nounset

# raise error in pipe
set -o pipefail


function quit_pb_option() {
    printf "\nOptions: --in_proteome <fastafile> --name <string> [--dev] [--nobuild] [--max] [--rlk_profile <hmm>] [--nlr_profile <hmm>] [--refine_only]\n"
    exit 1
}

if (( $# == 0)); then
  quit_pb_option
fi


echo "======================================================================================"
echo "||                                      LRRprofiler                                 ||"
echo "======================================================================================"

PROTEOME=""
NAME=""
rlk_profile=""
nlr_profile=""
devopt=0
nobuild=0
refine_only=0
export LRRPROFILER_HMMSEARCH_FILTER="--nobias"


printf "\n\n============== PARSING OPTIONS\n"
while (( $# > 0 )); do
    echo "parse option $1"
    case "$1" in
    --in_proteome)
        PROTEOME=$(readlink -f "$2"); shift 2;
        if [[ ! -f $PROTEOME ]];then
            echo "File $PROTEOME does not exist"
            quit_pb_option
        fi
        echo "    proteome file is $PROTEOME"
        ;;
    --name)
        NAME="$2" ; shift 2
        echo "    job name is $NAME"
        ;;
    --dev)
      ## development option; will conserve running folder with every temporary files
        devopt=1; shift 1
        echo "    dev option set in"
        ;;
    --nobuild)
      ## will skip HMM refining step (step1)
        nobuild=1; shift 1
        echo "    nobuild option set in"
        ;;
    --rlk_profile)
        [[ $# -ge 2 && -n "$2" ]] || quit_pb_option
        rlk_profile="$2"
        shift 2
        ;;
    --nlr_profile)
        [[ $# -ge 2 && -n "$2" ]] || quit_pb_option
        nlr_profile="$2"
        shift 2
        ;;
    --max)
        LRRPROFILER_HMMSEARCH_FILTER="--max"
        shift 1
        ;;
    --refine_only)
        refine_only=1
        shift 1
        ;;
    *)
      echo "Option $1 is unknown please ckeck your command line"
      quit_pb_option
      ;;
    esac
done

# Check required arguments
if [[ -z "$PROTEOME" || -z "$NAME" ]]; then
    echo "ERROR: --in_proteome and --name are required." >&2
    quit_pb_option
fi

if [[ $refine_only -eq 1 ]] && [[ $nobuild -eq 1 || ( -n "$rlk_profile" && -n "$nlr_profile" ) ]]; then
    echo "ERROR: --refine_only requires at least one profile to refine." >&2
    exit 1
fi

# Validate imported HMM profiles.
if [[ -n "$rlk_profile" ]]; then
    rlk_name=$(python3 "$LG_SCRIPT/validate_hmm_profile.py" \
        --profile="$rlk_profile" --kind rlk)
fi

if [[ -n "$nlr_profile" ]]; then
    nlr_name=$(python3 "$LG_SCRIPT/validate_hmm_profile.py" \
        --profile="$nlr_profile" --kind nlr)
fi

echo "    HMMER search mode: $LRRPROFILER_HMMSEARCH_FILTER"

# Variables
MAIN=$(pwd)
SCRIPT=${LG_SCRIPT}

export LRRPROFILER_RESDIR="$MAIN/Res_$NAME"

if ! mkdir "$LRRPROFILER_RESDIR"; then
    echo "ERROR: Cannot create results directory: $LRRPROFILER_RESDIR" >&2
    echo "Use a different job name or move the existing results." >&2
    exit 1
fi

export LRRPROFILER_TMP
LRRPROFILER_TMP=$(mktemp -d "$MAIN/tmp_LRRprofiler_XXXXXXXX")

#========================================================
#                       SCRIPT
#========================================================

echo -e "\n\n"

# Store imported and refined HMM profiles.
PROFILE_DIR="$LRRPROFILER_RESDIR/Res_step1"
mkdir "$PROFILE_DIR"

rlk_input=""
nlr_input=""

if [[ -n "$rlk_profile" ]]; then
    rlk_input=$(readlink -f -- "$rlk_profile")
    cp -- "$rlk_input" "$PROFILE_DIR/${rlk_name}.hmm"
    rlk_profile="$PROFILE_DIR/${rlk_name}.hmm"
fi

if [[ -n "$nlr_profile" ]]; then
    nlr_input=$(readlink -f -- "$nlr_profile")
    cp -- "$nlr_input" "$PROFILE_DIR/${nlr_name}.hmm"
    nlr_profile="$PROFILE_DIR/${nlr_name}.hmm"
fi

## STEP 0 : iTAK
##--------------------------------------------

echo "-----------------------"
echo "  STEP 0 : running iTAK"
echo -e "-----------------------\n"

"$SCRIPT/LRRprofiler_step0_itak.sh" "$PROTEOME" "$NAME"

## STEP 1 : Refining Profiles
##--------------------------------------------

echo -e "\n----------------------------"
echo "  STEP 1 : refining profiles"
echo -e "----------------------------\n"

## list Kinase and NB-ARC file
gawk '{print($1,$3,$4)}' $LRRPROFILER_RESDIR/Res_step0_itak/${NAME}_shiu_alignment.txt | sort -k1,1 -Vk2,3 | gawk 'BEGIN{prot="";start=0;end=0}{if($1==prot && $2<end){end=$3}else{if(prot!=""){print(prot,"Kinase",start,end)};prot=$1;start=$2;end=$3}}END{if(prot!=""){print(prot,"Kinase",start,end)}}' > $LRRPROFILER_TMP/ListeKinase.txt

hmmsearch -o /dev/null -Z 35000 "${LRRPROFILER_HMMSEARCH_FILTER}" --noali --domtblout $LRRPROFILER_TMP/NBARC.tbl ${LG_HMMlib}/NB-ARC.hmm $PROTEOME
gawk '$1!~/#/{print($1,$18,$19)}' $LRRPROFILER_TMP/NBARC.tbl | sort -k1,1 -Vk2,3 | gawk 'BEGIN{prot="";start=0;end=0}{if($1==prot && $2<end){end=$3}else{if(prot!=""){print(prot,"NB-ARC",start,end)};prot=$1;start=$2;end=$3}}END{if(prot!=""){print(prot,"NB-ARC",start,end)}}' > $LRRPROFILER_TMP/ListeNBARC.txt


# A. LRR-RLK profile
if [[ -n "$rlk_profile" ]]; then
    echo "Using imported LRR-RLK profile: $rlk_profile"

elif [[ $nobuild -eq 1 ]]; then
    echo "LRR-RLK profile refinement disabled"

elif [[ ! -s "$LRRPROFILER_TMP/ListeKinase.txt" ]]; then
    echo "No kinase candidates; skipping LRR-RLK profile refinement"

else
    echo "Running step 1 for LRR-RLK motifs"

    gawk '{if(NR==FNR){P[">"$1]=1}else{if($1~/>/){if(P[$1]==1){pr=1}else{pr=0}};if(pr==1){print}}}' \
        "$LRRPROFILER_TMP/ListeKinase.txt" "$PROTEOME" \
        > "$LRRPROFILER_TMP/subproteome_kinase.fasta"

    "$SCRIPT/LRRprofiler_step1_AmelioProfil.sh" \
        --in_proteins "$LRRPROFILER_TMP/subproteome_kinase.fasta" \
        --in_profile "$LG_HMMlib/SMART_LRR.hmm" \
        --out_profile_name "LRR_kinase_${NAME}.hmm"

    cp "$LRRPROFILER_TMP/ListeKinase.txt" "$PROFILE_DIR/"

    if [[ -s "$PROFILE_DIR/LRR_kinase_${NAME}.hmm" ]]; then
        rlk_profile="$PROFILE_DIR/LRR_kinase_${NAME}.hmm"
    fi
fi

# B. LRR-NLR profile
if [[ -n "$nlr_profile" ]]; then
    echo "Using imported LRR-NLR profile: $nlr_profile"

elif [[ $nobuild -eq 1 ]]; then
    echo "LRR-NLR profile refinement disabled"

elif [[ ! -s "$LRRPROFILER_TMP/ListeNBARC.txt" ]]; then
    echo "No NB-ARC candidates; skipping LRR-NLR profile refinement"

else
    echo "Running step 1 for LRR-NLR motifs"

    gawk '{if(NR==FNR){P[">"$1]=1}else{if($1~/>/){if(P[$1]==1){pr=1}else{pr=0}};if(pr==1){print}}}' \
        "$LRRPROFILER_TMP/ListeNBARC.txt" "$PROTEOME" \
        > "$LRRPROFILER_TMP/subproteome_NBARC.fasta"

    "$SCRIPT/LRRprofiler_step1_AmelioProfil.sh" \
        --in_proteins "$LRRPROFILER_TMP/subproteome_NBARC.fasta" \
        --in_profile "$LG_HMMlib/SMART_LRR.hmm" \
        --out_profile_name "LRR_NLR_${NAME}.hmm"

    cp "$LRRPROFILER_TMP/ListeNBARC.txt" "$PROFILE_DIR/"

    if [[ -s "$PROFILE_DIR/LRR_NLR_${NAME}.hmm" ]]; then
        nlr_profile="$PROFILE_DIR/LRR_NLR_${NAME}.hmm"
    fi
fi


if [[ $refine_only -eq 0 ]]; then

    ## STEP 2 : LRR detection
    ##--------------------------------------------

    echo -e "\n--------------------------------"
    echo "  STEP 2 : Search for LRR motifs"
    echo -e "--------------------------------\n"

    step2_args=(--in_proteome "$PROTEOME" --name "$NAME")

    if [[ -n "$rlk_profile" ]]; then
        step2_args+=(--rlk_profile "$rlk_profile")
    fi

    if [[ -n "$nlr_profile" ]]; then
        step2_args+=(--nlr_profile "$nlr_profile")
    fi

    "$SCRIPT/LRRprofiler_step2_RechercheLRR.sh" "${step2_args[@]}"

    ## STEP 3 : Sequence annotation
    ##--------------------------------------------

    echo -e "\n-----------------------------------------------"
    echo "  STEP 3 : Sequence annotation & classification"
    echo -e "-----------------------------------------------\n"

    $SCRIPT/LRRprofiler_step3_classification.sh --in_proteome $PROTEOME --name $NAME

else
    echo "Profile refinement completed. Skipping steps 2 and 3."
    echo "Profile directory: $PROFILE_DIR"
fi


## Write reproducibility manifest
##--------------------------------------------

python3 "$SCRIPT/write_manifest.py" \
    --name "$NAME" \
    --proteome "$PROTEOME" \
    --hmm-lib "$LG_HMMlib" \
    --hmmsearch-filter="$LRRPROFILER_HMMSEARCH_FILTER" \
    --nobuild "$nobuild" \
    --refine-only "$refine_only" \
    --dev "$devopt" \
    --rlk-input="$rlk_input" \
    --nlr-input="$nlr_input" \
    --rlk-profile="$rlk_profile" \
    --nlr-profile="$nlr_profile" \
    --rlk-candidates "$LRRPROFILER_TMP/ListeKinase.txt" \
    --nlr-candidates "$LRRPROFILER_TMP/ListeNBARC.txt" \
    --output "$LRRPROFILER_RESDIR/manifest.json"


## cleaning
##-------------------------------

if [[ $devopt -eq 0 ]];then
    cd $MAIN ; rm -r $LRRPROFILER_TMP
fi

#========================================================
#                      END
#========================================================
