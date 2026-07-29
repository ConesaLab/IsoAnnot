#!/usr/bin/env bash

POSITIONAL=()
INPUT_TYPE=""
DATABASE=""
GFF=""
GTF=""
FASTA=""

while [[ $# -gt 0 ]]
do
key="$1"

case $key in
    --input-type|--input_type)
    INPUT_TYPE="$2"
    shift 2
    ;;
    --database|--database_mode)
    DATABASE="$2"
    shift 2
    ;;
    --species)
    SPECIES="$2"
    shift 2
    ;;
    --gff)
    GFF="$2"
    shift 2
    ;;
    --gtf)
    GTF="$2"
    shift 2
    ;;
    --fasta)
    FASTA="$2"
    shift 2
    ;;
    --custom-layer-gff)
    CUSTOM_LAYER_GFF="$2"
    shift 2
    ;;
    --configfile)
    CONFIGFILE="$2"
    shift 2
    ;;
    --snakefile)
    SNAKEFILE="$2"
    shift 2
    ;;
    --outputdir)
    OUTPUTDIR="$2"
    shift 2
    ;;
    --config)
    CONFIG="$CONFIG $2"
    shift 2
    ;;
    --default)
    DEFAULT=YES
    shift
    ;;
    *)    # unknown option
    POSITIONAL+=("$1")
    shift
    ;;
esac
done
set -- "${POSITIONAL[@]}"

DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"

# Legacy backward compatibility inference
if [ -z "$INPUT_TYPE" ] && [ -n "$DATABASE" ]; then
    if [ "$DATABASE" == "mytranscripts" ]; then
        INPUT_TYPE="mytranscripts"
        DATABASE="both"
    elif [ "$DATABASE" == "ensembl" ]; then
        INPUT_TYPE="ensembl"
        DATABASE="ensembl_only"
    elif [ "$DATABASE" == "refseq" ]; then
        INPUT_TYPE="refseq"
        DATABASE="refseq_only"
    fi
fi

# Set defaults if still empty
INPUT_TYPE="${INPUT_TYPE:-mytranscripts}"
DATABASE="${DATABASE:-custom}"
SPECIES="${SPECIES:-custom_species}"

if [ -z "$OUTPUTDIR" ]; then
    OUTPUTDIR="$DIR"
fi

# Append custom GFF/GTF/FASTA options to Snakemake config string if provided
EXTRA_CONFIG=""
if [ -n "$GFF" ]; then
    EXTRA_CONFIG="$EXTRA_CONFIG gff_cdna=$GFF"
fi
if [ -n "$GTF" ]; then
    EXTRA_CONFIG="$EXTRA_CONFIG gtf_cdna=$GTF"
fi
if [ -n "$FASTA" ]; then
    EXTRA_CONFIG="$EXTRA_CONFIG fasta_ref=$FASTA"
fi

# Resolve Snakefile and Configfile paths
if [ -z "$SNAKEFILE" ]; then
    if [ -f "$DIR/config/${INPUT_TYPE}/${SPECIES}/Snakefile.smk" ]; then
        SNAKEFILE="$DIR/config/${INPUT_TYPE}/${SPECIES}/Snakefile.smk"
    elif [ "$INPUT_TYPE" == "mytranscripts" ]; then
        SNAKEFILE="$DIR/config/generic/Snakefile_mytranscripts.smk"
    else
        SNAKEFILE="$DIR/config/generic/Snakefile.smk"
    fi
fi

if [ -z "$CONFIGFILE" ]; then
    if [ -f "$DIR/config/${INPUT_TYPE}/${SPECIES}/config.yaml" ]; then
        CONFIGFILE="$DIR/config/${INPUT_TYPE}/${SPECIES}/config.yaml"
    elif [ -f "$DIR/config/mytranscripts/generic_config.yaml" ]; then
        CONFIGFILE="$DIR/config/mytranscripts/generic_config.yaml"
    else
        CONFIGFILE="$DIR/config/generic/config.yaml"
    fi
fi

if [ ! -f "$SNAKEFILE" ] || [ ! -f "$CONFIGFILE" ]; then
    echo "ERROR: The requested snakefile ($SNAKEFILE) or configfile ($CONFIGFILE) does not exist."
    exit 1
fi

echo "=========================================================="
echo "IsoAnnot Execution Mode Matrix:"
echo "  - Input Type:    $INPUT_TYPE"
echo "  - Database Mode: $DATABASE"
echo "  - Species:       $SPECIES"
echo "  - Snakefile:     $SNAKEFILE"
echo "  - Configfile:    $CONFIGFILE"
echo "=========================================================="

EXTRA_CONFIG_STR=""
if [ -n "$CUSTOM_LAYER_GFF" ]; then
    EXTRA_CONFIG_STR="custom_layer_gff=$CUSTOM_LAYER_GFF"
fi

exec snakemake -p --use-conda --conda-frontend conda \
    --snakefile "$SNAKEFILE" \
    --configfile "$CONFIGFILE" \
    --config input_type="$INPUT_TYPE" database="$DATABASE" db="$DATABASE" species="$SPECIES" path_output="$OUTPUTDIR" $EXTRA_CONFIG_STR $EXTRA_CONFIG $CONFIG \
    --directory "$DIR" \
    --cores ${SLURM_CPUS_PER_TASK:-8} all \
    --rerun-incomplete --nolock --resources n_downloads=1
