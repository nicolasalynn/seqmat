#!/usr/bin/env python3
"""SeqMat CLI: setup, organisms, summary, biotypes, count, list, search, info, test."""

import argparse
import sys
from pathlib import Path

from .config import (
    DEFAULT_ORGANISM_DATA,
    get_available_organisms,
    get_configured_organisms,
    get_default_organism,
    get_data_base,
    get_data_dir,
    get_organism_config,
    get_organism_info as get_organism_config_info,
)
from .data_setup import setup_genomics_data
from .discovery import (
    count_genes,
    get_gene_list,
    get_organism_info,
    list_available_organisms,
    list_gene_biotypes,
    print_data_summary,
    search_genes,
)
from .errors import DataUnavailableError


def test_installation(organism: str = None, verbose: bool = True) -> dict:
    """Smoke-test a SeqMat installation against a configured organism.

    Returns a dict with ``tests_passed``, ``tests_failed``, ``errors``, ``warnings``.
    Hits the full stack: config, gene listing, ``Gene.from_file``,
    ``Gene.from_position``, and ``SeqMat`` mutation/complement.
    """
    from .gene import Gene
    from .seqmat import SeqMat

    if organism is None:
        organism = get_default_organism()

    results = {"organism": organism, "tests_passed": 0, "tests_failed": 0, "errors": [], "warnings": []}

    def step(name: str, fn):
        if verbose:
            print(f"  {name}...", end=" ", flush=True)
        try:
            value = fn()
            results["tests_passed"] += 1
            if verbose:
                print("ok")
            return True, value
        except Exception as e:
            results["tests_failed"] += 1
            results["errors"].append(f"{name}: {e}")
            if verbose:
                print(f"FAIL ({e})")
            return False, None

    if verbose:
        print(f"Running comprehensive tests for {organism}")
        print("-" * 50)

    ok, _ = step("Configuration", lambda: get_organism_config(organism))
    if not ok:
        return results

    step("Genes table", lambda: count_genes(organism))

    def _search():
        if not search_genes(organism, "KRAS", limit=1):
            raise AssertionError("no match")

    step("Gene search", _search)

    def _gene_loading():
        names = get_gene_list(organism, "protein_coding", limit=5)
        if not names:
            raise ValueError("no protein-coding genes")
        return Gene.get(names[0], organism=organism)

    ok, gene = step("Gene loading", _gene_loading)
    if ok:
        def _position():
            if not Gene.from_position(gene.chrm, (1, 10**9), organism=organism):
                raise ValueError("Gene.from_position returned no hits")

        step("Position lookup", _position)

    def _seqmat():
        s = SeqMat("ATCGATCGATCG")
        assert s.complement(copy=True).seq == "TAGCTAGCTAGC"
        s.apply_mutations([(3, "C", "G")])
        assert s.seq == "ATGGATCGATCG" and s.mutations

    step("Sequence operations", _seqmat)

    if verbose:
        print("-" * 50)
        print(f"Passed: {results['tests_passed']}, failed: {results['tests_failed']}")
    return results


def cmd_setup(args):
    """Setup genomics data for an organism"""
    try:
        done = setup_genomics_data(
            basepath=args.path,
            organism=args.organism,
            force=args.force,
            pickup=args.pickup,
            from_prebuilt=not args.build_from_sources,
        )
        if done:
            print(f"✅ Set up {args.organism} data in {args.path}")
        else:
            print(f"ℹ️  {args.organism} is already set up (or {args.path} is not empty). "
                  "Use --force to overwrite or --pickup to resume.")
    except DataUnavailableError as e:
        print(f"❌ {e}")
        sys.exit(1)
    except Exception as e:
        print(f"❌ Error setting up data: {e}")
        sys.exit(1)


def cmd_list_organisms(args):
    """List supported/configured organisms."""
    print("🌍 Organism Support Status:")
    print("-" * 30)
    configured = set(get_configured_organisms())
    for org in sorted(set(get_available_organisms()) | configured):
        try:
            name = get_organism_config_info(org).get("name", org)
        except Exception:
            name = org
        status = "✅ Configured" if org in configured else "❌ Not configured"
        print(f"{org}: {name} - {status}")
    
    if not configured:
        print("\nTo set up data, run:")
        print("  seqmat setup --organism hg38")


def cmd_summary(args):
    """Print data summary"""
    print_data_summary()


def cmd_biotypes(args):
    """List gene biotypes for an organism"""
    if not args.organism:
        print("❌ Please specify an organism with --organism")
        sys.exit(1)
    
    biotypes = list_gene_biotypes(args.organism)
    
    if not biotypes:
        print(f"❌ No data found for organism '{args.organism}'")
        print("Available organisms:", ", ".join(list_available_organisms()))
        sys.exit(1)
    
    print(f"📊 Gene biotypes in {args.organism}:")
    print("-" * 30)
    counts = count_genes(args.organism)
    
    for biotype in biotypes:
        count = counts.get(biotype, 0)
        print(f"{biotype}: {count:,} genes")


def cmd_count(args):
    """Count genes for an organism/biotype"""
    if not args.organism:
        print("❌ Please specify an organism with --organism")
        sys.exit(1)
    
    counts = count_genes(args.organism, args.biotype)
    
    if not counts:
        print(f"❌ No data found for organism '{args.organism}'")
        sys.exit(1)
    
    if args.biotype:
        count = counts.get(args.biotype, 0)
        print(f"📊 {args.organism} {args.biotype}: {count:,} genes")
    else:
        print(f"📊 Gene counts for {args.organism}:")
        print("-" * 30)
        total = 0
        for biotype, count in sorted(counts.items()):
            print(f"{biotype}: {count:,} genes")
            total += count
        print("-" * 30)
        print(f"Total: {total:,} genes")


def cmd_list_genes(args):
    """List genes for an organism/biotype"""
    if not args.organism or not args.biotype:
        print("❌ Please specify both --organism and --biotype")
        sys.exit(1)
    
    genes = get_gene_list(args.organism, args.biotype, limit=args.limit)
    
    if not genes:
        print(f"❌ No genes found for {args.organism} {args.biotype}")
        sys.exit(1)
    
    print(f"📋 {args.organism} {args.biotype} genes ({len(genes)} shown):")
    print("-" * 50)
    
    for i, gene in enumerate(genes, 1):
        print(f"{i:4d}. {gene}")
    
    if args.limit and len(genes) == args.limit:
        total_count = count_genes(args.organism, args.biotype)
        total = total_count.get(args.biotype, 0)
        print(f"\n(Showing first {args.limit} of {total:,} total genes)")


def cmd_search(args):
    """Search for genes by name pattern"""
    if not args.organism or not args.query:
        print("❌ Please specify both --organism and --query")
        sys.exit(1)
    
    results = search_genes(
        organism=args.organism,
        query=args.query,
        biotype=args.biotype,
        limit=args.limit
    )
    
    if not results:
        print(f"❌ No genes found matching '{args.query}' in {args.organism}")
        sys.exit(1)
    
    print(f"🔍 Search results for '{args.query}' in {args.organism}:")
    print("-" * 50)
    
    for i, result in enumerate(results, 1):
        gene_id = result.get('gene_id', '')
        if gene_id:
            print(f"{i:2d}. {result['gene_name']} ({gene_id}) - {result['biotype']}")
        else:
            print(f"{i:2d}. {result['gene_name']} ({result['biotype']})")
    
    if len(results) == args.limit:
        print(f"\n(Showing first {args.limit} results)")


def cmd_info(args):
    """Show detailed information about an organism"""
    if not args.organism:
        print("❌ Please specify an organism with --organism")
        sys.exit(1)
    
    info = get_organism_info(args.organism)
    
    if "error" in info:
        print(f"❌ {info['error']}")
        sys.exit(1)
    
    print(f"ℹ️  Detailed information for {args.organism}:")
    print("=" * 40)
    data_avail = info.get("data_available", {})
    
    if "gene_counts" in data_avail:
        print("📊 Gene Data:")
        total_genes = 0
        for biotype, count in sorted(data_avail["gene_counts"].items()):
            print(f"  {biotype}: {count:,} genes")
            total_genes += count
        print(f"  Total: {total_genes:,} genes")
        print()
    
    if "chromosomes" in data_avail:
        chroms = data_avail["chromosomes"]
        print(f"🧬 Chromosome Data: {len(chroms)} chromosomes")
        print(f"  Available: {', '.join(sorted(chroms))}")
        print()
    
    print("📁 Data Paths:")
    for path_name, path_value in info["paths"].items():
        exists = "✅" if Path(path_value).exists() else "❌"
        print(f"  {path_name}: {exists} {path_value}")


def cmd_test(args):
    """Run SeqMat installation tests."""
    results = test_installation(args.organism, verbose=not args.quiet)
    sys.exit(1 if results["tests_failed"] > 0 else 0)


def main():
    """CLI entry point."""
    parser = argparse.ArgumentParser(prog="seqmat", description="SeqMat genomics data management CLI")
    subparsers = parser.add_subparsers(dest="command", help="Commands")

    setup_parser = subparsers.add_parser("setup", help="Set up genomics data")
    default_data_dir = str(get_data_base() or get_data_dir())
    setup_parser.add_argument("--path", default=default_data_dir,
                              help=f"Base path for data storage (default: {default_data_dir})")
    default_organism = get_default_organism()
    # Any supported organism can be set up, not only those already present.
    setup_parser.add_argument("--organism", default=default_organism, choices=sorted(DEFAULT_ORGANISM_DATA),
                             help=f"Organism to set up (default: {default_organism})")
    setup_parser.add_argument("--force", action="store_true", help="Force overwrite existing data")
    setup_parser.add_argument("--pickup", action="store_true", help="Resume interrupted setup, reuse existing downloaded files")
    setup_parser.add_argument(
        "--build-from-sources",
        action="store_true",
        help="Build genes.db from GTF/FASTA instead of downloading prebuilt data",
    )
    setup_parser.set_defaults(func=cmd_setup)

    organisms_parser = subparsers.add_parser("organisms", help="List supported/configured organisms")
    organisms_parser.set_defaults(func=cmd_list_organisms)

    summary_parser = subparsers.add_parser("summary", help="Show data summary")
    summary_parser.set_defaults(func=cmd_summary)

    biotypes_parser = subparsers.add_parser("biotypes", help="List gene biotypes")
    biotypes_parser.add_argument("--organism", help="Organism to query")
    biotypes_parser.set_defaults(func=cmd_biotypes)

    count_parser = subparsers.add_parser("count", help="Count genes")
    count_parser.add_argument("--organism", help="Organism to query")
    count_parser.add_argument("--biotype", help="Specific biotype to count")
    count_parser.set_defaults(func=cmd_count)

    list_parser = subparsers.add_parser("list", help="List genes")
    list_parser.add_argument("--organism", help="Organism to query")
    list_parser.add_argument("--biotype", help="Gene biotype")
    list_parser.add_argument("--limit", type=int, default=50, help="Maximum genes to show")
    list_parser.set_defaults(func=cmd_list_genes)

    search_parser = subparsers.add_parser("search", help="Search genes by name")
    search_parser.add_argument("--organism", help="Organism to search")
    search_parser.add_argument("--query", help="Gene name pattern to search")
    search_parser.add_argument("--biotype", help="Filter by biotype")
    search_parser.add_argument("--limit", type=int, default=20, help="Maximum results")
    search_parser.set_defaults(func=cmd_search)

    info_parser = subparsers.add_parser("info", help="Show organism information")
    info_parser.add_argument("--organism", help="Organism to query")
    info_parser.set_defaults(func=cmd_info)

    test_parser = subparsers.add_parser("test", help="Test SeqMat installation and data setup")
    test_parser.add_argument("--organism", help="Organism to test (uses default if not specified)")
    test_parser.add_argument("--quiet", action="store_true", help="Suppress detailed output")
    test_parser.set_defaults(func=cmd_test)

    args = parser.parse_args()
    if not args.command:
        parser.print_help()
        sys.exit(1)
    args.func(args)


if __name__ == "__main__":
    main()