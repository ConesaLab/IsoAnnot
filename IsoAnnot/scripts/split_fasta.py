#!/usr/bin/env python3
"""
Splits a FASTA into chunks that can be processed in parallel. The records keep their order and the chunks
are consecutive, so joining the results of the chunks gives the same lines as running the whole file.
"""

import argparse

from IsoAnnot import openfile


def record_lengths(fasta):
    """Number of bases of each record, in the order of the file."""
    lengths = []
    with openfile(fasta, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                lengths.append(0)
            elif lengths:
                lengths[-1] += len(line.strip())
    return lengths


def chunk_of_records(lengths, n_chunks):
    """
    Chunk of each record. A chunk is closed when it reaches its share of the bases, because the time of
    UtrScan grows with the length of the transcripts and not with their number.
    """
    total = sum(lengths)
    chunks, done = [], 0
    for length in lengths:
        chunks.append(min(done * n_chunks // total, n_chunks - 1) if total > 0 else 0)
        done += length
    return chunks


def split_fasta(fasta, outputs):
    """
    Writes the records of fasta to the files of outputs. Every file is created: with fewer records than
    chunks some of them are empty.
    """
    chunks = chunk_of_records(record_lengths(fasta), len(outputs))
    handles = [open(output, "w") for output in outputs]
    record = -1
    with openfile(fasta, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                record += 1
            if record >= 0:
                handles[chunks[record]].write(line)
    for handle in handles:
        handle.close()
    return chunks


def main():
    parser = argparse.ArgumentParser(description="Split a FASTA into consecutive chunks of about the same number of bases")
    parser.add_argument("--fasta", required=True, help="FASTA to split, gzipped or not")
    parser.add_argument("--chunks", required=True, nargs="+", help="One output FASTA for each chunk")
    args = parser.parse_args()

    chunks = split_fasta(args.fasta, args.chunks)
    print(f"{len(chunks)} records split into {len(args.chunks)} chunks, {len(set(chunks))} of them with records.")


if __name__ == "__main__":
    main()
