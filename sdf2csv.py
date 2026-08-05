"""sdf2csv.py

Convert one or many SDF files to CSV. The script accepts a single SDF file or
an input directory. By default it writes one CSV per SDF in the same folder as
the SDF. Options allow combining all SDFs into a single CSV, specifying an
output directory, and adding a computed SMILES column.

Usage examples:
  python sdf2csv.py file.sdf
  python sdf2csv.py /path/to/sdf_dir --outdir csv_out --combine
  python sdf2csv.py *.sdf --add-smiles
"""

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, inchi
import pandas as pd
import argparse
from pathlib import Path
import sys
from typing import List


def sdf_to_dataframe(sdf_path: Path) -> pd.DataFrame:
    """Read an SDF file and return a DataFrame of the molecule properties.

    Args:
        sdf_path: Path to the SDF file.
        add_smiles: If True, compute a canonical SMILES column named 'SMILES'.

    Returns:
        DataFrame with one row per molecule. Ensures a 'mol_index' column is
        present so that the resulting CSV is never completely empty when the
        file contains at least one readable molecule.
    """
    # Use sanitize=False to allow reading somewhat imperfect SDFs; we'll try to
    # sanitize each molecule individually and continue if that fails.
    try:
        suppl = Chem.SDMolSupplier(str(sdf_path), sanitize=False)
    except Exception as e:
        print(f"Error opening SDF file {sdf_path}: {e}", file=sys.stderr)
        return pd.DataFrame(columns=['mol_index'] + (['SMILES'] if add_smiles else []))

    data = []
    for i, mol in enumerate(suppl):
        if mol is None:
            # Skip unreadable entries but keep the user informed via stderr.
            print(f"Warning: molecule {i} in {sdf_path} could not be read", file=sys.stderr)
            continue
        # Try to sanitize, but if it fails we'll still attempt to extract props
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            print(f"Warning: molecule {i} in {sdf_path} could not be sanitized; continuing.", file=sys.stderr)
        props = mol.GetPropsAsDict()
        # Always include an index so DataFrame has at least one column when
        # molecules are present but have no SDF properties.
        props.setdefault('mol_index', i)

        # Extract molecule name: prefer the RDKit internal '_Name' property,
        # otherwise look for common SDF property keys (Name, TITLE, ID).
        name = None
        try:
            if mol.HasProp('_Name'):
                name = mol.GetProp('_Name')
        except Exception:
            name = None
        if not name:
            for k, v in props.items():
                if k and k.lower() in ('name', 'title', 'id'):
                    name = v
                    break
        props['Name'] = name

        # Always compute a canonical SMILES for each readable molecule.
        try:
            smi = Chem.MolToSmiles(mol, canonical=True)
        except Exception:
            smi = None
        props['SMILES'] = smi

        # Compute InChIKey from the molecule when possible. If that fails,
        # attempt to compute it from the SMILES string as a fallback.
        inchi_key = None
        try:
            inchi_key = inchi.MolToInchiKey(mol)
        except Exception:
            try:
                if smi:
                    tmp = Chem.MolFromSmiles(smi)
                    if tmp:
                        inchi_key = inchi.MolToInchiKey(tmp)
            except Exception:
                inchi_key = None
        props['InChIKey'] = inchi_key

        data.append(props)

    if not data:
        # No readable molecules found — return an empty frame with useful
        # columns so downstream code knows what to expect.
        columns = ['mol_index', 'Name', 'SMILES', 'InChIKey']
        return pd.DataFrame(columns=columns)

    df = pd.DataFrame(data)
    # Ensure consistent column order: mol_index, Name, SMILES, InChIKey, then the rest.
    cols = list(df.columns)
    ordered = []
    for pref in ['mol_index', 'Name', 'SMILES', 'InChIKey']:
        if pref in cols:
            ordered.append(pref)
    for c in cols:
        if c not in ordered:
            ordered.append(c)
    df = df[ordered]
    return df


def write_csv(df: pd.DataFrame, out_path: Path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)


def find_sdf_files(path: Path) -> List[Path]:
    if path.is_file() and path.suffix.lower() == '.sdf':
        return [path]
    if path.is_dir():
        return sorted(path.rglob('*.sdf'))
    # Try glob expansion for patterns (e.g. when passing *.sdf)
    matches = sorted(Path('.').glob(str(path)))
    return [p for p in matches if p.suffix.lower() == '.sdf']


def main(argv=None):
    parser = argparse.ArgumentParser(description='Convert SDF files to CSV.')
    parser.add_argument('input', nargs='+', help='SDF file(s), directories, or glob patterns')
    parser.add_argument('--outdir', '-o', type=Path, default=Path('.'), help='Output directory')
    parser.add_argument('--combine', '-c', action='store_true', help='Combine all input SDFs into a single CSV')
    parser.add_argument('--outname', type=str, default='combined.csv', help='Output filename when using --combine')
    parser.add_argument('--verbose', '-v', action='store_true')
    args = parser.parse_args(argv)

    # Collect all SDF files from the provided inputs
    sdf_files: List[Path] = []
    for inp in args.input:
        p = Path(inp)
        found = find_sdf_files(p)
        if not found and args.verbose:
            print(f'No SDF files found for input: {inp}', file=sys.stderr)
        sdf_files.extend(found)

    if not sdf_files:
        print('No SDF files found. Provide SDF file paths, directories or glob patterns.', file=sys.stderr)
        return 2

    args.outdir.mkdir(parents=True, exist_ok=True)

    if args.combine:
        # Build a single combined DataFrame. Use concat with ignore_index.
        dfs = []
        for sdf in sdf_files:
            if args.verbose:
                print(f'Reading {sdf}', file=sys.stderr)
            df = sdf_to_dataframe(sdf)
            if df.empty:
                if args.verbose:
                    print(f'No readable molecules found in {sdf}; skipping.', file=sys.stderr)
                continue
            # Add a source column so we know which file each row came from
            df.insert(0, 'source_file', str(sdf))
            dfs.append(df)

        if dfs:
            combined = pd.concat(dfs, ignore_index=True, sort=False)
        else:
            combined = pd.DataFrame()

        out_path = args.outdir / args.outname
        write_csv(combined, out_path)
        if args.verbose:
            print(f'Wrote combined CSV to {out_path}', file=sys.stderr)
        return 0

    # Otherwise write one CSV per SDF
    for sdf in sdf_files:
        if args.verbose:
            print(f'Processing {sdf}', file=sys.stderr)
        df = sdf_to_dataframe(sdf)
        if df.empty:
            print(f'Warning: no readable molecules found in {sdf}; skipping CSV write.', file=sys.stderr)
            continue
        out_name = sdf.stem + '.csv'
        out_path = args.outdir / out_name
        write_csv(df, out_path)
        if args.verbose:
            print(f'Wrote {out_path}', file=sys.stderr)

    return 0


if __name__ == '__main__':
    raise SystemExit(main())
