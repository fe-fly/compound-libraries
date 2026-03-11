#!/usr/bin/env python3
"""
query_library.py - Query the compound library SQLite database with filters.
"""

import argparse
import os
import sqlite3
import sys


def build_query(args):
    """Build SQL query from filter arguments."""
    conditions = []
    params = []

    if args.library:
        conditions.append("library = ?")
        params.append(args.library)

    if args.max_mw is not None:
        conditions.append("mw <= ?")
        params.append(args.max_mw)

    if args.min_mw is not None:
        conditions.append("mw >= ?")
        params.append(args.min_mw)

    if args.max_logp is not None:
        conditions.append("logp <= ?")
        params.append(args.max_logp)

    if args.min_logp is not None:
        conditions.append("logp >= ?")
        params.append(args.min_logp)

    if args.max_tpsa is not None:
        conditions.append("tpsa <= ?")
        params.append(args.max_tpsa)

    if args.max_rotbonds is not None:
        conditions.append("rotatable_bonds <= ?")
        params.append(args.max_rotbonds)

    if args.ro5_only:
        conditions.append("ro5_pass = 1")

    if args.no_pains:
        conditions.append("pains_flag = 0")

    if args.no_reactive:
        conditions.append("reactive_flag = 0")

    if args.max_hbd is not None:
        conditions.append("hbd <= ?")
        params.append(args.max_hbd)

    if args.max_hba is not None:
        conditions.append("hba <= ?")
        params.append(args.max_hba)

    if args.min_qed is not None:
        conditions.append("qed >= ?")
        params.append(args.min_qed)

    where = " AND ".join(conditions) if conditions else "1=1"
    limit_clause = f" LIMIT {args.limit}" if args.limit else ""

    sql = f"SELECT smiles, name, library, mw, logp, tpsa, hbd, hba, rotatable_bonds, qed, ro5_pass, pains_flag, reactive_flag FROM compounds WHERE {where}{limit_clause}"
    return sql, params


def main():
    parser = argparse.ArgumentParser(description="Query compound library database")
    parser.add_argument("--db", type=str,
                        default=os.path.expanduser("~/.fly/compound_libraries.db"),
                        help="SQLite database path")
    parser.add_argument("--library", type=str, help="Filter by library name")
    parser.add_argument("--max-mw", type=float, help="Maximum molecular weight")
    parser.add_argument("--min-mw", type=float, help="Minimum molecular weight")
    parser.add_argument("--max-logp", type=float, help="Maximum LogP")
    parser.add_argument("--min-logp", type=float, help="Minimum LogP")
    parser.add_argument("--max-tpsa", type=float, help="Maximum TPSA")
    parser.add_argument("--max-rotbonds", type=int, help="Maximum rotatable bonds")
    parser.add_argument("--max-hbd", type=int, help="Maximum H-bond donors")
    parser.add_argument("--max-hba", type=int, help="Maximum H-bond acceptors")
    parser.add_argument("--min-qed", type=float, help="Minimum QED score")
    parser.add_argument("--ro5-only", action="store_true", help="Only Ro5-passing compounds")
    parser.add_argument("--no-pains", action="store_true", help="Exclude PAINS flagged")
    parser.add_argument("--no-reactive", action="store_true", help="Exclude reactive flagged")
    parser.add_argument("--limit", type=int, default=10000, help="Max compounds to return")
    parser.add_argument("--output", type=str, help="Output SMILES file (default: stdout)")
    parser.add_argument("--tsv", action="store_true", help="Output as TSV with all properties")

    args = parser.parse_args()

    if not os.path.exists(args.db):
        print(f"ERROR: Database not found: {args.db}", file=sys.stderr)
        sys.exit(1)

    conn = sqlite3.connect(args.db)
    sql, params = build_query(args)

    cursor = conn.execute(sql, params)
    rows = cursor.fetchall()
    conn.close()

    # Determine output target
    out = open(args.output, "w") if args.output else sys.stdout

    try:
        if args.tsv:
            header = "smiles\tname\tlibrary\tmw\tlogp\ttpsa\thbd\thba\trotatable_bonds\tqed\tro5_pass\tpains_flag\treactive_flag"
            out.write(header + "\n")
            for row in rows:
                out.write("\t".join(str(v) if v is not None else "" for v in row) + "\n")
        else:
            for row in rows:
                smi, name = row[0], row[1]
                if name:
                    out.write(f"{smi} {name}\n")
                else:
                    out.write(f"{smi}\n")
    finally:
        if args.output:
            out.close()

    total = len(rows)
    print(f"# Returned {total} compounds", file=sys.stderr)


if __name__ == "__main__":
    main()
