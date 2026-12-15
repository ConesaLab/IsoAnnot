#! /usr/bin/env bash

# The command as it was typed, for the record of the run (isoannot_run.yaml)
export ISOANNOT_COMMAND="$0 $*"

usage() {
    cat <<USAGE
Usage: isoannot.sh --species <species> --outputdir <folder> [--isoforms <file>] [--databases <list>] [options]

  --species <name>      Species of a configuration in config/species/: hsapiens, mmusculus...
                        Not needed for a run without databases (--isoforms with --genome)
  --outputdir <folder>  Folder of the run, one per run
  --isoforms <file>     Your isoforms (long reads), which are then what is annotated: a GTF (.gtf, .gtf.gz)
                        or a FASTA (.fa, .fasta, .fna, .fas), not gzipped. Without it, the transcripts of
                        the first database of --databases are annotated
  --databases <list>    Databases of the run: ensembl, refseq, both separated by a comma, or none. The
                        first one is the main one: the one that is annotated, or the one your isoforms
                        are compared with. Without it, a run with isoforms uses the databases of the
                        species, Ensembl first. A run without isoforms has to name them

Your own files. A relative path is taken from the folder you launch from:
  --annotation <file>   Your annotation, a GFF3 or a GTF with gene models, features of your own or both.
                        Repeat the option to give several files
  --genome <fasta>      Genome FASTA of a run without the Ensembl database, not gzipped
  --chromosome_names <table>
                        Table of chromosome names, for inputs that name the chromosomes in another way
                        than the genome: one chromosome per row, all its names in tab-separated columns
  --name <name>         Name of the species of a run without databases: it names the output file and
                        the folders of the run (custom by default)

Other options:
  --shareddir <folder>  Folder shared by the runs: downloads, tools and conda environments
                        (\$ISOANNOT_SHARED, or ~/.isoannot by default)
  --scratch <folder>    Folder on a local disk where RepeatMasker works
  --config key=value... Configuration values, for example layer_go=no. The options above can also be
                        given this way: gtf_cdna= or fasta_cdna= (--isoforms), custom_annotation=
                        (--annotation, several files separated by commas), genome_fasta= (--genome),
                        chromosome_names= (--chromosome_names),
                        species_name= and prefix= (--name)
  --cores <number>      Number of cores of the run (\$SLURM_CPUS_PER_TASK, or 8 by default)
  --dry-run             List the jobs of the run and stop: no job is run
  --configfile <file>   Configuration file with values that change or add to the ones of the species
  --snakefile <file>    Snakefile, instead of the one of the species
  --unlock              Remove the lock that a killed run left in its folder, and stop
  --version             Print the version and exit
  --help                Print this help and exit

Examples:
  isoannot.sh --species hsapiens --databases ensembl,refseq --outputdir results
  isoannot.sh --species hsapiens --isoforms isoforms.gtf --outputdir results
  isoannot.sh --genome genome.fa --annotation my_annotation.gff3 --isoforms isoforms.gtf \\
      --name mybug --outputdir results
USAGE
}

# A relative path is taken from the folder isoannot.sh is launched in, as --outputdir is: Snakemake works in the run folder
# An option that takes a value stops the launcher when the value is missing: at the end of the command, or when
# the next word is another option (--outputdir --species hsapiens)
need_value() {
    if [[ $# -lt 2 || "$2" == --* ]]
    then
        echo "The option $1 needs a value. Run isoannot.sh --help to see the options"
        exit 1
    fi
}

absolute_path() {
    if [[ "$1" == /* ]]
    then
        printf '%s\n' "$1"
    else
        printf '%s\n' "$PWD/$1"
    fi
}

ANNOTATIONS=()
# Empty, so a CONFIG variable from the environment is not passed to snakemake
CONFIG=""
while [[ $# -gt 0 ]]
do
key="$1"

case $key in
    --configfile)
    need_value "$@"
    CONFIGFILE="$2"
    shift # past argument
    shift # past value
    ;;
    --snakefile)
    need_value "$@"
    SNAKEFILE="$2"
    shift # past argument
    shift # past value
    ;;
    --databases)
    need_value "$@"
    DATABASES="$2"
    shift # past argument
    shift # past value
    ;;
    --species)
    need_value "$@"
    SPECIES="$2"
    shift # past argument
    shift # past value
    ;;
    --outputdir)
    need_value "$@"
    OUTPUTDIR="$2"
    shift # past argument
    shift # past value
    ;;
    --scratch)
    need_value "$@"
    SCRATCH="$2"
    shift # past argument
    shift # past value
    ;;
    --shareddir)
    need_value "$@"
    SHAREDDIR="$2"
    shift # past argument
    shift # past value
    ;;
    --genome)
    need_value "$@"
    GENOME="$2"
    shift # past argument
    shift # past value
    ;;
    --chromosome_names)
    need_value "$@"
    CHROMOSOME_NAMES="$2"
    shift # past argument
    shift # past value
    ;;
    --annotation)
    need_value "$@"
    # The option can be repeated. One value can also be several files separated by commas, as custom_annotation is
    IFS=',' read -ra ANNOTATION_FILES <<< "$2"
    ANNOTATIONS+=("${ANNOTATION_FILES[@]}")
    shift # past argument
    shift # past value
    ;;
    --isoforms)
    need_value "$@"
    ISOFORMS="$2"
    shift # past argument
    shift # past value
    ;;
    --name)
    need_value "$@"
    NAME="$2"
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
    # Another word (-n, a stray value) stops the launcher: snakemake would read it as an option or reject it
    while [[ $# -gt 0 && "$1" != --* ]]
    do
        if [[ "$1" == *=* ]]
        then
            CONFIG="$CONFIG $1"
        else
            echo "--config only takes key=value pairs, and this is not one: $1"
            exit 1
        fi
        shift # past value
    done
    ;;
    --cores)
    need_value "$@"
    CORES="$2"
    shift # past argument
    shift # past value
    ;;
    --dry-run)
    DRYRUN=YES
    shift # past argument
    ;;
    --version)
    SHOW_VERSION=YES
    shift # past argument
    ;;
    --help|-h)
    usage
    exit 0
    ;;
    *)    # An option with a typo used to be dropped without a word, and the run went on without it
    echo "isoannot.sh does not know the option: $1. Run isoannot.sh --help to see the options"
    exit 1
    ;;
esac
done

DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"

# The version is kept in one place, scripts/IsoAnnot.py
VERSION="$( sed -n 's/^__version__ = "\(.*\)"$/\1/p' "$DIR/scripts/IsoAnnot.py" )"

if [ "$SHOW_VERSION" = "YES" ]
then
    echo "IsoAnnot $VERSION"
    exit 0
fi


# The databases of the run, the main one first: ensembl, refseq, both separated by a comma, or none
if [ -n "$DATABASES" ]
then
    DATABASES="${DATABASES,,}"
    case "$DATABASES" in
        ensembl|refseq|ensembl,refseq|refseq,ensembl|none)
        ;;
        *)
        echo "--databases takes ensembl, refseq, both separated by a comma (ensembl,refseq) or none, and this is not one of them: $DATABASES"
        exit 1
        ;;
    esac
fi

# A run with the genome of the user and no species is the run without databases
if [ -z "$SPECIES" ] && [ -n "$GENOME" ]
then
    SPECIES="custom"
fi

if [ -z "$SPECIES" ]
then
    echo "You need to provide the species name, ie: hsapiens, mmusculus..."
    exit 1
fi

# The files of the user, given with their own options, are passed to snakemake as the config keys they stand for
OPTION_CONFIG=()
if [ -n "$DATABASES" ]
then
    OPTION_CONFIG+=("databases=$DATABASES")
fi

if [ -n "$GENOME" ]
then
    OPTION_CONFIG+=("genome_fasta=$(absolute_path "$GENOME")")
fi

if [ -n "$CHROMOSOME_NAMES" ]
then
    OPTION_CONFIG+=("chromosome_names=$(absolute_path "$CHROMOSOME_NAMES")")
fi

if [ ${#ANNOTATIONS[@]} -gt 0 ]
then
    ANNOTATION_LIST=""
    for ANNOTATION in "${ANNOTATIONS[@]}"
    do
        ANNOTATION_LIST="$ANNOTATION_LIST,$(absolute_path "$ANNOTATION")"
    done
    OPTION_CONFIG+=("custom_annotation=${ANNOTATION_LIST#,}")
fi

if [ -n "$ISOFORMS" ]
then
    # A GTF or a FASTA, from the name of the file
    case "${ISOFORMS,,}" in
        # A gzipped GTF is fine: it is written again with the chromosome names of the genome before SQANTI3 reads it
        *.gtf|*.gtf.gz)
        OPTION_CONFIG+=("gtf_cdna=$(absolute_path "$ISOFORMS")")
        ;;
        *.fa|*.fasta|*.fna|*.fas)
        OPTION_CONFIG+=("fasta_cdna=$(absolute_path "$ISOFORMS")")
        ;;
        *.gz)
        echo "--isoforms takes a FASTA that is not gzipped, because SQANTI3 does not read a gzipped one. Decompress it first: gunzip -k $ISOFORMS"
        exit 1
        ;;
        *)
        echo "--isoforms takes a GTF (.gtf) or a FASTA (.fa, .fasta, .fna, .fas), and the name of $ISOFORMS does not say which one it is. Rename it, or give it with --config gtf_cdna=<file> or --config fasta_cdna=<file>"
        exit 1
        ;;
    esac
fi

if [ -n "$NAME" ]
then
    if [ "$SPECIES" != "custom" ]
    then
        echo "--name is for a run without databases (--species custom). A run of --species $SPECIES takes its names from its configuration"
        exit 1
    fi
    # The name is part of the output file and of the folders of the run
    if [[ ! "$NAME" =~ ^[A-Za-z0-9_.-]+$ ]]
    then
        echo "--name can only have letters, numbers, underscores, dots and hyphens: $NAME"
        exit 1
    fi
    # The folders of a species start with a capital letter: Hsapiens, Mybug
    OPTION_CONFIG+=("species_name=$NAME" "prefix=${NAME^}")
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

# The cores of the run: --cores, then the CPUs of the SLURM job, then 8
if [ -z "$CORES" ]
then
    CORES="${SLURM_CPUS_PER_TASK:-8}"
elif [[ ! "$CORES" =~ ^[1-9][0-9]*$ ]]
then
    echo "--cores takes a whole number from 1: $CORES"
    exit 1
fi

# A file of the user that does not exist stops the launcher here, not after the downloads of the run
for USER_FILE in "ISOFORMS:--isoforms" "GENOME:--genome" "CHROMOSOME_NAMES:--chromosome_names"
do
    USER_OPTION="${USER_FILE#*:}"
    USER_FILE="${USER_FILE%%:*}"
    if [ -n "${!USER_FILE}" ] && [ ! -f "${!USER_FILE}" ]
    then
        echo "The file given with $USER_OPTION does not exist: ${!USER_FILE}"
        exit 1
    fi
done
for ANNOTATION in "${ANNOTATIONS[@]}"
do
    if [ ! -f "$ANNOTATION" ]
    then
        echo "The file given with --annotation does not exist: $ANNOTATION"
        exit 1
    fi
done

if [ -z "$SNAKEFILE" ]
then
    # It finds what the run annotates and includes the Snakefile of that mode
    SNAKEFILE="$DIR/config/generic/Snakefile_run.smk"
fi

# The configuration of the species. A file given with --configfile is read after it, so it only needs the
# values that it changes or adds
SPECIES_CONFIG="$DIR/config/species/${SPECIES}.yaml"
if [ ! -f "$SNAKEFILE" ] || [ ! -f "$SPECIES_CONFIG" ]
then
    echo "The snakefile or configfile requested do not exist. Please, make sure that you are using a supported species."
    exit 1
fi
CONFIGFILES=("$SPECIES_CONFIG")
if [ -n "$CONFIGFILE" ]
then
    if [ ! -f "$CONFIGFILE" ]
    then
        echo "The file given with --configfile does not exist: $CONFIGFILE"
        exit 1
    fi
    CONFIGFILES+=("$(absolute_path "$CONFIGFILE")")
fi

# First line of every run, so the log says which version made the output
echo "IsoAnnot $VERSION"
# The shared folder can take tens of GB, so the user is told where it is
echo "Shared folder: $SHAREDDIR"

# A run that was killed leaves its folder locked. --unlock removes the lock and stops
if [ "$UNLOCK" = "YES" ]
then
    exec snakemake --unlock --snakefile "$SNAKEFILE" --configfile "${CONFIGFILES[@]}" --config "path_output=$OUTPUTDIR" "shared_dir=$SHAREDDIR" ${SCRATCH:+"scratch_dir=$SCRATCH"} "${OPTION_CONFIG[@]}" $CONFIG --directory "$OUTPUTDIR" --cores 1 all
fi

# No --nolock: Snakemake refuses a second run in a folder where one is still running
exec snakemake -p --use-conda --conda-frontend conda --conda-prefix "$SHAREDDIR/conda" --snakefile "$SNAKEFILE" --configfile "${CONFIGFILES[@]}" --config "path_output=$OUTPUTDIR" "shared_dir=$SHAREDDIR" ${SCRATCH:+"scratch_dir=$SCRATCH"} "${OPTION_CONFIG[@]}" $CONFIG --directory "$OUTPUTDIR" --cores "$CORES" all --rerun-incomplete --resources n_downloads=1 ${DRYRUN:+-n}
