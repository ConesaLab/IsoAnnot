#! /usr/bin/env bash

# The command as it was typed, for the record of the run (isoannot_run.yaml)
export ISOANNOT_COMMAND="$0 $*"

usage() {
    cat <<USAGE
Usage: isoannot.sh --database <ensembl|refseq|mytranscripts> --species <species> --outputdir <folder> [options]

  --database <name>     ensembl or refseq: annotate the reference transcripts of the species.
                        mytranscripts: annotate your own isoforms (long reads)
  --species <name>      Species of a configuration in config/<database>/: hsapiens, mmusculus...
                        Not needed for a run without databases (--database mytranscripts with --genome)
  --outputdir <folder>  Folder of the run, one per run

Your own files. A relative path is taken from the folder you launch from:
  --isoforms <file>     Your isoforms (mytranscripts), as a GTF (.gtf, .gtf.gz) or a FASTA (.fa, .fasta,
                        .fna, .fas), not gzipped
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
  --configfile <file>   Configuration file, instead of the one of the species
  --snakefile <file>    Snakefile, instead of the one of the species
  --unlock              Remove the lock that a killed run left in its folder, and stop
  --version             Print the version and exit
  --help                Print this help and exit

Examples:
  isoannot.sh --database ensembl --species hsapiens --outputdir results
  isoannot.sh --database mytranscripts --species hsapiens --outputdir results --isoforms isoforms.gtf
  isoannot.sh --database mytranscripts --outputdir results --genome genome.fa \\
      --annotation my_annotation.gff3 --isoforms isoforms.gtf --name mybug
USAGE
}

# A relative path is taken from the folder isoannot.sh is launched in, as --outputdir is: Snakemake works in the run folder
absolute_path() {
    if [[ "$1" == /* ]]
    then
        printf '%s\n' "$1"
    else
        printf '%s\n' "$PWD/$1"
    fi
}

POSITIONAL=()
ANNOTATIONS=()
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
    --genome)
    GENOME="$2"
    shift # past argument
    shift # past value
    ;;
    --chromosome_names)
    CHROMOSOME_NAMES="$2"
    shift # past argument
    shift # past value
    ;;
    --annotation)
    # The option can be repeated. One value can also be several files separated by commas, as custom_annotation is
    IFS=',' read -ra ANNOTATION_FILES <<< "$2"
    ANNOTATIONS+=("${ANNOTATION_FILES[@]}")
    shift # past argument
    shift # past value
    ;;
    --isoforms)
    ISOFORMS="$2"
    shift # past argument
    shift # past value
    ;;
    --name)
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
    --help|-h)
    usage
    exit 0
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

# A long-read run with the genome of the user and no species is the run without databases
if [ -z "$SPECIES" ] && [ "$DATABASE" = "mytranscripts" ] && [ -n "$GENOME" ]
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
    exec snakemake --unlock --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE "path_output=$OUTPUTDIR" "shared_dir=$SHAREDDIR" ${SCRATCH:+"scratch_dir=$SCRATCH"} "${OPTION_CONFIG[@]}" $CONFIG --directory "$OUTPUTDIR" --cores 1 all
fi

# No --nolock: Snakemake refuses a second run in a folder where one is still running
exec snakemake -p --use-conda --conda-frontend conda --conda-prefix "$SHAREDDIR/conda" --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE "path_output=$OUTPUTDIR" "shared_dir=$SHAREDDIR" ${SCRATCH:+"scratch_dir=$SCRATCH"} "${OPTION_CONFIG[@]}" $CONFIG --directory "$OUTPUTDIR" --cores ${SLURM_CPUS_PER_TASK:-8} all --rerun-incomplete --resources n_downloads=1 #-n
#exec snakemake -p --use-conda --conda-frontend conda --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE $CONFIG --directory $DIR --cores 8 all  --rerun-incomplete --nolock --summary
#exec snakemake -p --nolock --use-conda --conda-frontend conda --snakefile $SNAKEFILE --configfile $CONFIGFILE --config db=$DATABASE $CONFIG --directory $DIR --cores 8 all --rerun-incomplete --dag | dot -Tsvg > dag.svg
