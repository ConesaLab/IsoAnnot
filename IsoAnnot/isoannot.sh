#! /usr/bin/env bash

# The command as it was typed, for the record of the run (isoannot_run.yaml)
export ISOANNOT_COMMAND="$0 $*"

POSITIONAL=()
# Empty, so a CONFIG variable from the environment is not passed to snakemake
CONFIG=""
while [[ $# -gt 0 ]]
do
key="$1"

case $key in
    --configfile)
    CONFIGFILE="$2"
    shift # past argument
    shift # past value
    ;;
    --snakefile)
    SNAKEFILE="$2"
    shift # past argument
    shift # past value
    ;;
    --database)
    DATABASE="$2"
    shift # past argument
    shift # past value
    ;;
    --species)
    SPECIES="$2"
    shift # past argument
    shift # past value
    ;;
    --outputdir)
    OUTPUTDIR="$2"
    shift # past argument
    shift # past value
    ;;
    --scratch)
    SCRATCH="$2"
    shift # past argument
    shift # past value
    ;;
    --shareddir)
    SHAREDDIR="$2"
    shift # past argument
    shift # past value
    ;;
    --unlock)
    UNLOCK=YES
    shift # past argument
    ;;
    --config)
    shift # past argument
    # Take every key=value up to the next --option, so --config a=1 b=2 keeps b=2 too.
    # The quoted form --config "a=1 b=2" still works because $CONFIG is word-split below.
    # Other words (-n, a stray value) are not passed on: snakemake would read them as options or reject them
    while [[ $# -gt 0 && "$1" != --* ]]
    do
        if [[ "$1" == *=* ]]
        then
            CONFIG="$CONFIG $1"
        else
            echo "Warning: --config only takes key=value pairs. Ignoring: $1" >&2
        fi
        shift # past value
    done
    ;;
    --default)
    DEFAULT=YES
    shift # past argument
    ;;
    --version)
    SHOW_VERSION=YES
    shift # past argument
    ;;
    *)    # unknown option
    POSITIONAL+=("$1") # save it in an array for later
    shift # past argument
    ;;
esac
done
set -- "${POSITIONAL[@]}" # restore positional parameters

DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"
SHADOW_DIR="$( paste -d'/' <(echo "$DIR") <(paste -d'_' <( echo ".$SPECIES" ) <( echo "$DATABASE" )) )"

# The version is kept in one place, scripts/IsoAnnot.py
VERSION="$( sed -n 's/^__version__ = "\(.*\)"$/\1/p' "$DIR/scripts/IsoAnnot.py" )"

if [ "$SHOW_VERSION" = "YES" ]
then
    echo "IsoAnnot $VERSION"
    exit 0
fi


if [ -z "$DATABASE" ]
then
    echo "You need to provide the database name: refseq, ensembl or mytranscripts"
    exit 1
fi

if [ -z "$SPECIES" ]
then
    echo "You need to provide the species name, ie: hsapiens, mmusculus..."
    exit 1
fi

# Every run has its own folder: the results, the logs and Snakemake's own records (.snakemake) go there,
# and nothing is written in the install folder
if [ -z "$OUTPUTDIR" ]
then
    echo "You need to provide the folder of the run with --outputdir"
    exit 1
fi

# run_nucimport and run_repeatmasker cd before using their paths, so a relative
# --outputdir has to be made absolute. It is taken from the current folder
if [[ "$OUTPUTDIR" != /* ]]
then
    OUTPUTDIR="$PWD/$OUTPUTDIR"
fi

# What every run can reuse is kept in the shared folder: the conda environments, the downloads, RepeatMasker and
# the NucImport cache
if [ -z "$SHAREDDIR" ]
then
    SHAREDDIR="${ISOANNOT_SHARED:-$HOME/.isoannot}"
fi
if [[ "$SHAREDDIR" != /* ]]
then
    SHAREDDIR="$PWD/$SHAREDDIR"
fi

# RepeatMasker cd's into the scratch folder, so a relative --scratch is made absolute like --outputdir
if [ -n "$SCRATCH" ] && [[ "$SCRATCH" != /* ]]
then
    SCRATCH="$PWD/$SCRATCH"
fi

if [ -z "$SNAKEFILE" ]
then
    SNAKEFILE="$DIR/config/${DATABASE}/${SPECIES}/Snakefile.smk"
fi

if [ -z "$CONFIGFILE" ]
then
    CONFIGFILE="$DIR/config/${DATABASE}/${SPECIES}/config.yaml"
fi

if [ ! -f $SNAKEFILE ] || [ ! -f $CONFIGFILE ]
then
    echo "The snakefile or configfile requested do not exist. Please, make sure that you are using a supported species."
    exit 1
fi

# TODO ASK the user the directory where they want to store the final annotation. Connect with isoannot.sh script


# First line of every run, so the log says which version made the output
echo "IsoAnnot $VERSION"
# The shared folder can take tens of GB, so the user is told where it is
echo "Shared folder: $SHAREDDIR"

# A run that was killed leaves its folder locked. --unlock removes the lock and stops
if [ "$UNLOCK" = "YES" ]
then
    exec snakemake --unlock --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE "path_output=$OUTPUTDIR" "shared_dir=$SHAREDDIR" ${SCRATCH:+"scratch_dir=$SCRATCH"} $CONFIG --directory "$OUTPUTDIR" --cores 1 all
fi

# No --nolock: Snakemake refuses a second run in a folder where one is still running
exec snakemake -p --use-conda --conda-frontend conda --conda-prefix "$SHAREDDIR/conda" --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE "path_output=$OUTPUTDIR" "shared_dir=$SHAREDDIR" ${SCRATCH:+"scratch_dir=$SCRATCH"} $CONFIG --directory "$OUTPUTDIR" --cores ${SLURM_CPUS_PER_TASK:-8} all --rerun-incomplete --resources n_downloads=1 #-n
#exec snakemake -p --use-conda --conda-frontend conda --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE $CONFIG --directory $DIR --cores 8 all  --rerun-incomplete --nolock --summary
#exec snakemake -p --nolock --use-conda --conda-frontend conda --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE $CONFIG --directory $DIR --cores 8 all --rerun-incomplete --dag | dot -Tsvg > dag.svg
