#!/bin/bash
# Title: InterProScan installation script for IsoAnnot
# Author: Darío González
# Description: This file installs InterProScan within IsoAnnot

set -u

# 5.78-109.0 is the last release of InterProScan 5. InterProScan 6 runs on Nextflow and containers, so it is not a drop-in update.
INTERPROSCAN_VERSION="5.78-109.0"
INTERPROSCAN="https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${INTERPROSCAN_VERSION}/interproscan-${INTERPROSCAN_VERSION}-64-bit.tar.gz"
# MD5 of the release, as published next to the file and in its GitHub release
INTERPROSCAN_MD5="3bb9a0794e9d69a0418a5298cdb04445"
PFAM_VERSION="38.2"

SIGNALP_DOWNLOAD_PAGE="https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=signalp&version=4.1&packageversion=4.1g&platform=Linux"
TMHMM_DOWNLOAD_PAGE="https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=tmhmm&version=2.0c&packageversion=2.0c&platform=Linux"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INSTALL_DIR="${SCRIPT_DIR}/software/interproscan"
TARBALL=""
SIGNALP_TARBALL=""
TMHMM_TARBALL=""
LICENSED_FROM=""
MODE="install"

usage() {
    cat <<EOF
InterProScan ${INTERPROSCAN_VERSION} installation script for IsoAnnot

IsoAnnot runs two licensed programs inside InterProScan, SignalP 4.1 and TMHMM 2.0c. They are free for academic use,
but you have to accept their licences and download them yourself (Linux packages):
  SignalP 4.1: ${SIGNALP_DOWNLOAD_PAGE}
  TMHMM 2.0c:  ${TMHMM_DOWNLOAD_PAGE}

Install from scratch (downloads 6.6 GB):
  $0 --signalp <signalp-4.1g.Linux.tar.gz> --tmhmm <tmhmm-2.0c.Linux.tar.gz>

Update an older install, taking SignalP and TMHMM from it:
  $0 --licensed-from <folder of the old InterProScan> --dir <new folder>

Other uses:
  $0 --fix-paths     After moving the IsoAnnot or InterProScan folder: SignalP keeps its own absolute path.
  $0 --check         Only checks that the install is complete.

Options:
  --dir <folder>       Where InterProScan is installed (default: ${INSTALL_DIR}).
                       The folder must not exist: an install is never overwritten.
  --tarball <file>     Release file already downloaded (interproscan-${INTERPROSCAN_VERSION}-64-bit.tar.gz), for computers
                       without internet access. Its checksum is checked as well.
EOF
}

error() {
    echo "ERROR: $1" >&2
    exit 1
}

while [ $# -gt 0 ]; do
    case "$1" in
        --dir|--tarball|--signalp|--tmhmm|--licensed-from)
            [ $# -ge 2 ] || error "$1 needs a value."
            case "$1" in
                --dir) INSTALL_DIR="$2" ;;
                --tarball) TARBALL="$2" ;;
                --signalp) SIGNALP_TARBALL="$2" ;;
                --tmhmm) TMHMM_TARBALL="$2" ;;
                --licensed-from) LICENSED_FROM="$2" ;;
            esac
            shift 2 ;;
        --fix-paths) MODE="fix-paths"; shift ;;
        --check) MODE="check"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) usage >&2; error "Unknown option $1." ;;
    esac
done

# SignalP is a Perl script with its own folder written inside
set_signalp_path() {
    local signalp="$1/bin/signalp/4.1/signalp"
    grep -q '^[[:space:]]*\$ENV{SIGNALP} *=' "$signalp" || error "No \$ENV{SIGNALP} line in ${signalp}. Is it the signalp script of SignalP 4.1?"
    sed -i "s|^\([[:space:]]*\$ENV{SIGNALP} *= *\).*|\1'$(realpath "$1/bin/signalp/4.1")';|" "$signalp"
}

# Lists everything that is missing, instead of stopping at the first file, and returns 1 if the install cannot run IsoAnnot
check_install() {
    local dir="$1" missing=0 file
    for file in interproscan.sh interproscan-5.jar interproscan.properties \
                bin/ncoils/2.2.1/ncoils bin/mobidb/idrpred-cli.py bin/hmmer/hmmer3/3.3/hmmsearch \
                data/pfam/${PFAM_VERSION}/pfam_a.hmm data/pfam/${PFAM_VERSION}/pfam_a.hmm.h3m data/pfam/${PFAM_VERSION}/pfam_a.dat; do
        if [ ! -s "${dir}/${file}" ]; then
            echo "  Missing from InterProScan ${INTERPROSCAN_VERSION}: ${file}" >&2
            missing=1
        fi
    done
    for file in bin/signalp/4.1/signalp bin/signalp/4.1/bin/nnhowplayer.Linux_x86_64 bin/signalp/4.1/lib/FASTA.pm; do
        if [ ! -s "${dir}/${file}" ]; then
            echo "  Missing from SignalP 4.1: ${file}" >&2
            missing=1
        fi
    done
    for file in bin/tmhmm/2.0c/decodeanhmm.Linux_x86_64 data/tmhmm/2.0c/TMHMM2.0.model; do
        if [ ! -s "${dir}/${file}" ]; then
            echo "  Missing from TMHMM 2.0c: ${file}" >&2
            missing=1
        fi
    done
    if [ -s "${dir}/bin/signalp/4.1/signalp" ] && ! grep -q "ENV{SIGNALP} *= *'$(realpath "${dir}/bin/signalp/4.1")'" "${dir}/bin/signalp/4.1/signalp"; then
        echo "  SignalP has the path of another folder. Run: $0 --fix-paths --dir ${dir}" >&2
        missing=1
    fi
    for file in binary.signalp.path binary.tmhmm.path tmhmm.model.path; do
        if [ -s "${dir}/interproscan.properties" ] && ! grep -q "^${file}=" "${dir}/interproscan.properties"; then
            echo "  Missing from interproscan.properties: ${file}" >&2
            missing=1
        fi
    done
    return $missing
}

# InterProScan needs Java 11, Python 3.8 and Perl 5 when it runs. IsoAnnot gives Java and Python through a conda environment,
# so here they are only reported.
report_requirements() {
    local program
    for program in java python3 perl; do
        if command -v $program > /dev/null; then
            echo "  $program: $($program --version 2>&1 | grep -v '^$' | head -n 1)"
        else
            echo "  $program: not found in this shell"
        fi
    done
}

finish_check() {
    echo "# Checking the install in $1 #"
    if ! check_install "$1"; then
        error "The InterProScan install in $1 is incomplete (see the lines above). IsoAnnot cannot run with it."
    fi
    echo "Programs found in this shell (InterProScan ${INTERPROSCAN_VERSION} needs Java 11 or later, Python 3.8 or later and Perl 5):"
    report_requirements
    echo "The InterProScan install in $1 is complete."
}

if [ "$MODE" = "check" ]; then
    finish_check "$INSTALL_DIR"
    exit 0
fi

if [ "$MODE" = "fix-paths" ]; then
    [ -s "${INSTALL_DIR}/bin/signalp/4.1/signalp" ] || error "No SignalP in ${INSTALL_DIR}/bin/signalp/4.1."
    set_signalp_path "$INSTALL_DIR"
    finish_check "$INSTALL_DIR"
    exit 0
fi

#### INSTALL ####

echo "         ###################################################"
echo "         ## InterProScan installation script for IsoAnnot ##"
echo "         ###################################################"
echo

# Everything the user has to provide is checked before the download of 6.6 GB
[ -e "$INSTALL_DIR" ] && error "${INSTALL_DIR} already exists. Remove it, or choose another folder with --dir."
if [ -n "$LICENSED_FROM" ]; then
    [ -z "${SIGNALP_TARBALL}${TMHMM_TARBALL}" ] || error "Use --licensed-from, or --signalp with --tmhmm, not both."
    for FILE in bin/signalp/4.1/signalp bin/signalp/4.1/bin/nnhowplayer.Linux_x86_64 bin/tmhmm/2.0c/decodeanhmm.Linux_x86_64 data/tmhmm/2.0c/TMHMM2.0.model; do
        [ -s "${LICENSED_FROM}/${FILE}" ] || error "${LICENSED_FROM} has no ${FILE}: SignalP and TMHMM cannot be taken from it."
    done
elif [ -z "$SIGNALP_TARBALL" ] || [ -z "$TMHMM_TARBALL" ]; then
    usage >&2
    error "SignalP and TMHMM are needed: give --signalp and --tmhmm, or --licensed-from."
else
    [ -s "$SIGNALP_TARBALL" ] || error "File ${SIGNALP_TARBALL} not found."
    [ -s "$TMHMM_TARBALL" ] || error "File ${TMHMM_TARBALL} not found."
fi
[ -z "$TARBALL" ] || [ -s "$TARBALL" ] || error "File ${TARBALL} not found."

mkdir -p "$(dirname "$INSTALL_DIR")" || error "Cannot create $(dirname "$INSTALL_DIR")."
INSTALL_DIR="$(realpath "$INSTALL_DIR")"
# The install is built in a temporary folder and renamed at the end, so an interrupted one is never taken as complete
PARTIAL_DIR="${INSTALL_DIR}.partial"
rm -rf "$PARTIAL_DIR"

DOWNLOADED=""
if [ -z "$TARBALL" ]; then
    TARBALL="$(dirname "$INSTALL_DIR")/$(basename "$INTERPROSCAN")"
    DOWNLOADED="$TARBALL"
    echo "# Downloading InterProScan ${INTERPROSCAN_VERSION} (6.6 GB) #"
    echo "This may take a while"
    MAX_RETRIES=3
    TRY=0
    while [ $TRY -lt $MAX_RETRIES ]; do
        # -c goes on with a download that was cut
        wget -c -O "$TARBALL" "$INTERPROSCAN"
        if [ "$(md5sum "$TARBALL" | awk '{print $1}')" = "$INTERPROSCAN_MD5" ]; then
            break
        fi
        echo "The downloaded file is corrupted!"
        echo "Retrying..."
        TRY=$((TRY + 1))
        rm -f "$TARBALL"
    done
    [ $TRY -lt $MAX_RETRIES ] || error "Failed to download and verify ${INTERPROSCAN} after ${TRY} attempts. Check the internet access of this computer, or download the file elsewhere and give it with --tarball."
fi

echo "# Checking integrity of the release file #"
DOWNLOADED_HASH=$(md5sum "$TARBALL" | awk '{print $1}')
[ "$DOWNLOADED_HASH" = "$INTERPROSCAN_MD5" ] || error "The MD5 of ${TARBALL} is ${DOWNLOADED_HASH} and not ${INTERPROSCAN_MD5}: it is not the release ${INTERPROSCAN_VERSION}, or it is corrupted."

echo "# Decompressing the release into ${PARTIAL_DIR} #"
mkdir -p "$PARTIAL_DIR"
tar -pxzf "$TARBALL" -C "$PARTIAL_DIR" --strip-components 1 || error "Could not decompress ${TARBALL}. Is there enough space in $(dirname "$INSTALL_DIR")?"

# The release has its HMM files indexed already: without -f, setup.py only indexes what is missing
echo "## Configuring InterProScan ##"
if command -v python3 > /dev/null; then
    (cd "$PARTIAL_DIR" && python3 setup.py interproscan.properties) || error "setup.py of InterProScan failed."
else
    echo "python3 not found: the HMM files are not indexed again. The checks below say if an index is missing."
fi

echo "# Installing SignalP 4.1 and TMHMM 2.0c #"
mkdir -p "$PARTIAL_DIR/bin/signalp/4.1" "$PARTIAL_DIR/bin/tmhmm/2.0c" "$PARTIAL_DIR/data/tmhmm/2.0c"
if [ -n "$LICENSED_FROM" ]; then
    cp -r "${LICENSED_FROM}/bin/signalp/4.1/." "$PARTIAL_DIR/bin/signalp/4.1/" || error "Could not copy SignalP from ${LICENSED_FROM}."
    cp -r "${LICENSED_FROM}/bin/tmhmm/2.0c/." "$PARTIAL_DIR/bin/tmhmm/2.0c/" || error "Could not copy TMHMM from ${LICENSED_FROM}."
    cp -r "${LICENSED_FROM}/data/tmhmm/2.0c/." "$PARTIAL_DIR/data/tmhmm/2.0c/" || error "Could not copy the TMHMM model from ${LICENSED_FROM}."
    # Left by the earlier versions of this script
    rm -f "$PARTIAL_DIR/bin/signalp/4.1/signalp_backup"
else
    TEMP_DIR="${PARTIAL_DIR}/licensed_temp"
    mkdir -p "$TEMP_DIR/signalp" "$TEMP_DIR/tmhmm"
    tar -xzf "$SIGNALP_TARBALL" -C "$TEMP_DIR/signalp" --strip-components=1 || error "Could not decompress ${SIGNALP_TARBALL}."
    tar -xzf "$TMHMM_TARBALL" -C "$TEMP_DIR/tmhmm" --strip-components=1 || error "Could not decompress ${TMHMM_TARBALL}."
    [ -d "$TEMP_DIR/tmhmm/bin" ] && [ -d "$TEMP_DIR/tmhmm/lib" ] || error "${TMHMM_TARBALL} has no bin and lib folders: it is not the Linux package of TMHMM 2.0c."
    cp -r "$TEMP_DIR/signalp/." "$PARTIAL_DIR/bin/signalp/4.1/"
    cp -r "$TEMP_DIR/tmhmm/bin/." "$PARTIAL_DIR/bin/tmhmm/2.0c/"
    cp -r "$TEMP_DIR/tmhmm/lib/." "$PARTIAL_DIR/data/tmhmm/2.0c/"
    rm -rf "$TEMP_DIR"
fi

# The licensed analyses are deactivated until their paths are in interproscan.properties
cat >> "$PARTIAL_DIR/interproscan.properties" <<EOF


# SignalP
signalp_euk.signature.library.release=4.1
signalp_gram_positive.signature.library.release=4.1
signalp_gram_negative.signature.library.release=4.1
binary.signalp.path=bin/signalp/4.1/signalp
signalp.perl.library.dir=bin/signalp/4.1/lib


# TMHMM
tmhmm.signature.library.release=2.0c
binary.tmhmm.path=bin/tmhmm/2.0c/decodeanhmm.Linux_x86_64
tmhmm.model.path=data/tmhmm/2.0c/TMHMM2.0.model
EOF

mv "$PARTIAL_DIR" "$INSTALL_DIR" || error "Could not rename ${PARTIAL_DIR} to ${INSTALL_DIR}."
[ -s "$INSTALL_DIR/bin/signalp/4.1/signalp" ] && set_signalp_path "$INSTALL_DIR"

finish_check "$INSTALL_DIR"

if [ -n "$DOWNLOADED" ]; then
    echo "# Removing the downloaded file #"
    rm -f "$DOWNLOADED"
fi

echo
echo "Your installation of InterProScan ${INTERPROSCAN_VERSION} is complete!"
if [ "$INSTALL_DIR" != "$(realpath -m "${SCRIPT_DIR}/software/interproscan")" ]; then
    echo "It is not in the default folder: run IsoAnnot with --config interproscan_path=${INSTALL_DIR}/interproscan.sh"
fi
