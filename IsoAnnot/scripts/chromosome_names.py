#!/usr/bin/env python3
"""
Writes the table of chromosome names of a run. Each row is one sequence of the genome: its name in the
genome first, then the other names the same sequence has in the inputs (1, chr1, NC_000001.11, Chr01).
The other names come from NCBI's table of the species (chr2acc) and from the table of the user, and the
two are joined when they share a name. Every script translates the chromosomes of its inputs to the
first column, so the genome of the run decides the names.
"""

import argparse, logging, os, sys
from IsoAnnot import openfile, argparse_nullable

# The mitochondrion is M in UCSC and GENCODE genomes (chrM) and MT in Ensembl and in NCBI's table
MITOCHONDRION_NAMES = ("MT", "M")


def name_key(name):
    """chr1, Chr1 and 1 are one name, and so are chrM, M and MT."""
    key = name.lower()
    if key.startswith("chr"):
        key = key[3:]
    return "mt" if key == "m" else key


def read_genome_names(fasta_file):
    names = []
    with openfile(fasta_file, "rt") as read_handler:
        for line in read_handler:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
    return names


def read_table(table_file, one_row_per_name=False):
    """
    Reads a table of chromosome names: one sequence per row, all its names in the columns. Empty cells are
    skipped, so a table with one column per source (UCSC's chromAlias) can be given as it is.

    :param one_row_per_name: stop when a name is in two rows, because the two rows would be read as one sequence
    :return: list of rows, each one a list of names
    """
    rows, row_of = [], {}
    with openfile(table_file, "rt") as read_handler:
        for line in read_handler:
            if line.startswith("#") or not line.strip():
                continue
            cells = line.rstrip("\n").split("\t") if "\t" in line else line.split()
            names = list(dict.fromkeys(cell.strip() for cell in cells if cell.strip()))
            for name in names:
                if one_row_per_name and name in row_of:
                    raise ValueError(f"The name {name} is in two rows of {table_file} ({' '.join(row_of[name])} and "
                                     f"{' '.join(names)}). Each row is one sequence of the genome, so a name can only "
                                     f"be in one row.")
                row_of[name] = names
            rows.append(names)
    return rows


def join_rows(tables):
    """Rows of different tables that share a name are the same sequence: they become one group of names."""
    groups, group_of = [], {}
    for rows in tables:
        for names in rows:
            shared = sorted({group_of[name] for name in names if name in group_of})
            if shared:
                target = shared[0]
                for other in shared[1:]:
                    for name in groups[other]:
                        group_of[name] = target
                    groups[target].extend(groups[other])
                    groups[other] = []
            else:
                target = len(groups)
                groups.append([])
            for name in names:
                if name not in group_of:
                    group_of[name] = target
                    groups[target].append(name)
    return [group for group in groups if group]


def genome_name_of(group, genome_names, genome_by_key):
    """
    The sequence of the genome that a group of names stands for: one of the names as the genome writes it,
    or else written in another way (chr1 for 1, chrM for MT). None when the genome does not have it.
    """
    found = {name for name in group if name in genome_names}
    if not found:
        found = {genome_by_key[name_key(name)] for name in group if name_key(name) in genome_by_key}
    if len(found) > 1:
        raise ValueError(f"The tables of chromosome names say that {' and '.join(sorted(found))} are the same sequence "
                         f"({' '.join(group)}), but the genome has both. Each row has to be one sequence of the genome.")
    return found.pop() if found else None


def build_table(genome_names, tables, all_sequences=False):
    """
    :param all_sequences: also write the sequences of the genome that no table names, so their other ways of
                          writing (chr1 for 1) are known. For the genome of the user; with the Ensembl genome
                          the rows stay those of the tables, which some scripts read as the list of chromosomes.
    :return: rows as (genome name, other names), and the groups of names that the genome does not have
    """
    genome_set = set(genome_names)
    by_key, ambiguous = {}, set()
    for name in genome_names:
        key = name_key(name)
        if key in by_key:
            ambiguous.add(key)
        by_key[key] = name
    genome_by_key = {key: name for key, name in by_key.items() if key not in ambiguous}

    other_names, not_in_genome = {}, []
    for group in join_rows(tables):
        genome_name = genome_name_of(group, genome_set, genome_by_key)
        if genome_name is None:
            not_in_genome.append(group)
            continue
        if genome_name in other_names:
            raise ValueError(f"Two rows of the tables of chromosome names are the sequence {genome_name} of the genome: "
                             f"{' '.join(other_names[genome_name])} and {' '.join(group)}. Write them as one row.")
        other_names[genome_name] = [name for name in group if name != genome_name]

    taken = genome_set | {name for names in other_names.values() for name in names}
    rows = []
    for genome_name in genome_names:
        if genome_name not in other_names and not all_sequences:
            continue
        names = other_names.get(genome_name, [])
        if "mt" in {name_key(name) for name in [genome_name] + names}:
            names = names + [name for name in MITOCHONDRION_NAMES if name not in taken]
        rows.append((genome_name, names))
    return rows, not_in_genome


def main():
    parser = argparse.ArgumentParser(description="Write the table of chromosome names of a run")
    parser.add_argument("--genome", required=True, help="Genome FASTA of the run")
    parser.add_argument("--ncbi_table", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="NCBI's table of chromosome names and accessions (chr2acc)")
    parser.add_argument("--user_table", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="Table of the user: one sequence per row, all its names in tab-separated columns")
    parser.add_argument("--all_sequences", action="store_true",
                        help="Write every sequence of the genome, also those that the tables do not name")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    try:
        genome_names = read_genome_names(args.genome)
        tables = []
        if args.ncbi_table:
            tables.append(read_table(args.ncbi_table))
        if args.user_table:
            tables.append(read_table(args.user_table, one_row_per_name=True))
        rows, not_in_genome = build_table(genome_names, tables, args.all_sequences)

        n_named = sum(len(rows_of_table) for rows_of_table in tables)
        if n_named and len(not_in_genome) == n_named:
            raise ValueError(f"None of the chromosome names of {' and '.join(filter(None, [args.ncbi_table, args.user_table]))} "
                             f"is in the genome {args.genome}, which has {', '.join(genome_names[:5])} ... Give a table "
                             f"with the names of the genome in one column and the other names of each chromosome in "
                             f"the next ones: --chromosome_names table.tsv")
        if not_in_genome:
            examples = ", ".join(group[0] for group in not_in_genome[:10])
            logging.warning(f"{len(not_in_genome)} sequences of the tables of chromosome names are not in the genome "
                            f"{args.genome}, for example {examples}. What the inputs have on them is left out.")

        with open(f"{args.output}.tmp", "w") as output_file:
            output_file.write("#genome\tother_names\n")
            for genome_name, names in rows:
                output_file.write("\t".join([genome_name] + names) + "\n")
        os.replace(f"{args.output}.tmp", args.output)
        logging.info(f"{len(rows)} sequences of the genome written to {args.output}")
    except Exception as ex:
        logging.error(str(ex))
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
